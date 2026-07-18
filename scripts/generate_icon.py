"""
Generate the meroPy app icon (master PNG + per-OS .ico / .icns) from
scratch with Pillow. Re-run this any time the design needs tweaking:

    python scripts/generate_icon.py

Design: a minimalist peptide "chain" of beads (colored with meroPy's
own catalytic-type palette) on a dark rounded-square badge, split by a
vertical bar at the scissile bond, with each bead labeled by its
Schechter & Berger nomenclature position (P2, P1, P1', P2') -- a visual
nod to what the tool actually does (locating protease cleavage sites).

Outputs (written to assets/icon/):
    icon_master.png   1024x1024 master, supersampled + antialiased
    icon_<n>.png       individual PNG sizes (16/32/48/64/128/256/512)
    icon.ico           Windows multi-resolution icon
    icon.icns          macOS icon (built via iconutil if available,
                        otherwise via Pillow's ICNS writer as a fallback)
"""

import os
import shutil
import subprocess
import sys
import tempfile

from PIL import Image, ImageDraw, ImageFont

OUT_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets", "icon"
)

SUPERSAMPLE = 4
SIZE = 1024 * SUPERSAMPLE

# meroPy's own catalytic-type color palette (see get_catalytic_type_color_scheme)
COLOR_A = (39, 174, 96)  # Aspartic - green
COLOR_C = (155, 89, 182)  # Cysteine - purple
COLOR_S = (231, 76, 60)  # Serine - red
COLOR_M = (52, 152, 219)  # Metallo - blue
COLOR_T = (233, 30, 99)  # Threonine - pink
COLOR_UNKNOWN = (149, 165, 166)  # Unknown - gray

BG_TOP = (18, 22, 30)  # near-black charcoal
BG_BOTTOM = (30, 38, 48)  # slightly lighter charcoal-navy

LINE_COLOR = (210, 214, 220, 255)  # light neutral, reads on dark background
LABEL_COLOR = (235, 238, 242, 255)


def _find_font(size):
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "C:\\Windows\\Fonts\\arialbd.ttf",
    ]
    for path in candidates:
        if os.path.exists(path):
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def make_master():
    img = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))

    # --- Dark rounded-square background ---
    gradient = Image.new("RGB", (1, SIZE), color=0)
    for y in range(SIZE):
        t = y / (SIZE - 1)
        r = int(BG_TOP[0] + (BG_BOTTOM[0] - BG_TOP[0]) * t)
        g = int(BG_TOP[1] + (BG_BOTTOM[1] - BG_TOP[1]) * t)
        b = int(BG_TOP[2] + (BG_BOTTOM[2] - BG_TOP[2]) * t)
        gradient.putpixel((0, y), (r, g, b))
    gradient = gradient.resize((SIZE, SIZE))

    mask = Image.new("L", (SIZE, SIZE), 0)
    mask_draw = ImageDraw.Draw(mask)
    corner_radius = int(SIZE * 0.22)
    margin = int(SIZE * 0.03)
    mask_draw.rounded_rectangle(
        [margin, margin, SIZE - margin, SIZE - margin],
        radius=corner_radius,
        fill=255,
    )
    img.paste(gradient, (0, 0), mask)

    draw = ImageDraw.Draw(img)

    # --- Peptide chain with a gap at the scissile bond ---
    # Only 2 beads per side (4 total) so the design stays legible down to
    # 16x16. The whole composition (beads + bar + labels) is vertically
    # centered within the canvas.
    bead_r = int(SIZE * 0.10)
    gap = int(SIZE * 0.10)
    spacing = int(SIZE * 0.24)

    label_font_size = int(SIZE * 0.075)
    font = _find_font(label_font_size)
    label_gap = int(SIZE * 0.04)

    # Vertically center: beads row + gap to labels + label height.
    label_h = label_font_size
    composition_h = bead_r * 2 + label_gap + label_h
    cy = SIZE // 2 - composition_h // 2 + bead_r

    left_colors = [COLOR_A, COLOR_S]  # P2, P1 (left-to-right, P1 nearest the cut)
    right_colors = [COLOR_M, COLOR_T]  # P1', P2' (left-to-right)
    left_labels = ["P2", "P1"]
    right_labels = ["P1'", "P2'"]

    inner_offset = gap // 2 + bead_r
    left_centers = [
        SIZE // 2 - inner_offset - spacing,
        SIZE // 2 - inner_offset,
    ]
    right_centers = [
        SIZE // 2 + inner_offset,
        SIZE // 2 + inner_offset + spacing,
    ]

    line_w = int(SIZE * 0.022)

    def draw_chain(centers, colors, labels):
        # connecting line first (behind beads)
        draw.line(
            [(centers[0], cy), (centers[-1], cy)],
            fill=LINE_COLOR,
            width=line_w,
        )
        for cx, color, label in zip(centers, colors, labels):
            draw.ellipse(
                [cx - bead_r, cy - bead_r, cx + bead_r, cy + bead_r],
                fill=(*color, 255),
                outline=(255, 255, 255, 255),
                width=int(SIZE * 0.014),
            )
            text_bbox = draw.textbbox((0, 0), label, font=font)
            text_w = text_bbox[2] - text_bbox[0]
            text_h = text_bbox[3] - text_bbox[1]
            draw.text(
                (
                    cx - text_w / 2 - text_bbox[0],
                    cy + bead_r + label_gap - text_bbox[1],
                ),
                label,
                font=font,
                fill=LABEL_COLOR,
            )

    draw_chain(left_centers, left_colors, left_labels)
    draw_chain(right_centers, right_colors, right_labels)

    # --- Cleavage mark: a vertical bar dividing the two halves ---
    bar_half_h = int(bead_r * 1.3)
    bar_w = int(SIZE * 0.028)
    draw.line(
        [(SIZE // 2, cy - bar_half_h), (SIZE // 2, cy + bar_half_h)],
        fill=LABEL_COLOR,
        width=bar_w,
    )

    master = img.resize((1024, 1024), Image.LANCZOS)
    return master


def save_sizes(master, sizes):
    paths = {}
    for size in sizes:
        resized = master.resize((size, size), Image.LANCZOS)
        path = os.path.join(OUT_DIR, f"icon_{size}.png")
        resized.save(path)
        paths[size] = path
    return paths


def build_ico(master, ico_path, sizes):
    master.save(
        ico_path,
        format="ICO",
        sizes=[(s, s) for s in sizes],
    )


def build_icns(master, size_paths, icns_path):
    iconutil = shutil.which("iconutil")
    if iconutil and sys.platform == "darwin":
        with tempfile.TemporaryDirectory() as tmp:
            iconset = os.path.join(tmp, "icon.iconset")
            os.makedirs(iconset)
            # iconutil expects this exact naming/size convention.
            mapping = {
                16: "icon_16x16.png",
                32: "icon_16x16@2x.png",
                32.1: "icon_32x32.png",
                64: "icon_32x32@2x.png",
                128: "icon_128x128.png",
                256: "icon_128x128@2x.png",
                256.1: "icon_256x256.png",
                512: "icon_256x256@2x.png",
                512.1: "icon_512x512.png",
                1024: "icon_512x512@2x.png",
            }
            for size, name in mapping.items():
                px = int(size)
                master.resize((px, px), Image.LANCZOS).save(os.path.join(iconset, name))
            subprocess.run(
                ["iconutil", "-c", "icns", iconset, "-o", icns_path], check=True
            )
            return
    # Fallback: Pillow can also write .icns directly (works cross-platform,
    # though iconutil-built .icns files are the macOS-native path).
    master.save(icns_path, format="ICNS")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    master = make_master()
    master.save(os.path.join(OUT_DIR, "icon_master.png"))

    sizes = [16, 32, 48, 64, 128, 256, 512, 1024]
    save_sizes(master, sizes)

    build_ico(master, os.path.join(OUT_DIR, "icon.ico"), [16, 32, 48, 64, 128, 256])
    build_icns(master, None, os.path.join(OUT_DIR, "icon.icns"))

    print(f"Icon assets written to {OUT_DIR}")


if __name__ == "__main__":
    main()
