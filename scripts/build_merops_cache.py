"""
Build (or upgrade) the unified MEROPS cache bundled with meroPy.

The cache is a single ``merops_data.pkl`` containing both specificity tables:

    family    -> used by the default meroPy frequency scoring
    protease  -> used by the Samorodnitsky z-score scoring
    substrate -> per-site substrate cleavage table (Target Protein tab)

Usage
-----
    python scripts/build_merops_cache.py                 # download fresh data
    python scripts/build_merops_cache.py path/to/Substrate_search.txt
    python scripts/build_merops_cache.py --output some/other/merops_data.pkl

By default the file is written to the repository root, which is where
``meropy.spec`` picks it up when packaging the app.
"""

import argparse
import os
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

import meroPy  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source",
        nargs="?",
        help="Raw MEROPS substrate export. Downloaded from MEROPS if omitted.",
    )
    parser.add_argument(
        "--output",
        default=os.path.join(REPO_ROOT, meroPy.MEROPS_CACHE_FILENAME),
        help="Where to write the cache (default: repository root).",
    )
    args = parser.parse_args()

    analyzer = meroPy.MeropsAnalyzer(use_local_data=False)

    if args.source:
        with open(args.source, "r", encoding="utf-8") as f:
            cleavage_text = f.read()
        print(f"Read {args.source}")
    else:
        cleavage_text = analyzer.download_merops_substrate_data(save_to_file=False)
        if not cleavage_text:
            sys.exit("Could not download MEROPS data.")

    family_data = analyzer.parse_merops_cleavage_data(cleavage_text)
    protease_data = analyzer.parse_merops_protease_data(cleavage_text)
    substrate_df = meroPy.parse_merops_substrate_cleavages(
        cleavage_text, aa_3to1=analyzer.aa_3to1
    )

    if not family_data or not protease_data or substrate_df.empty:
        sys.exit("Parsed data was empty; refusing to write a cache.")

    path = meroPy.write_merops_cache(
        family_data=family_data,
        protease_data=protease_data,
        substrate_data=substrate_df,
        path=args.output,
    )

    size_mb = os.path.getsize(path) / 1024**2
    print(
        f"\n✓ Wrote {path} ({size_mb:.1f} MB)\n"
        f"  {len(family_data)} families (meroPy scoring)\n"
        f"  {len(protease_data)} proteases (Samorodnitsky scoring)\n"
        f"  {len(substrate_df)} substrate cleavage sites "
        f"({substrate_df['substrate_acc'].nunique()} substrates)"
    )


if __name__ == "__main__":
    main()
