"""
Protein sequence retrieval for the Target Protein tab.

MEROPS records substrate cleavages by UniProt accession and residue number
but does not distribute substrate sequences, so full-length sequences come
from (in order of preference):

1. a user-supplied FASTA file (offline use),
2. the on-disk JSON cache in the app-data directory,
3. the UniProt REST API (``https://rest.uniprot.org``).

Gene-name queries are resolved through the UniProt search endpoint.
"""

import json
import os
import re
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import requests

import meroPy

UNIPROT_REST = "https://rest.uniprot.org/uniprotkb"
SEQUENCE_CACHE_FILENAME = "uniprot_sequences.json"
REQUEST_TIMEOUT = 20

# UniProt accession: P12345, Q9Y6K9, A0A024R161, optionally with -N isoform.
ACCESSION_RE = re.compile(
    r"^[OPQ][0-9][A-Z0-9]{3}[0-9]|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"
)


@dataclass
class ProteinRecord:
    accession: str
    sequence: str
    name: str = ""
    organism: str = ""
    gene: str = ""
    source: str = ""  # "fasta" | "cache" | "uniprot" | "user-data"
    extra: Dict[str, str] = field(default_factory=dict)

    @property
    def length(self) -> int:
        return len(self.sequence)


def extract_accession(protein_id: str) -> str:
    """
    Pull a UniProt accession out of common protein-ID styles:
    ``sp|P02765|FETUA_HUMAN`` → ``P02765``; ``P02765-2`` → ``P02765``;
    anything else is returned stripped and unchanged.
    """
    if protein_id is None:
        return ""
    pid = str(protein_id).strip()
    if "|" in pid:
        parts = pid.split("|")
        for part in parts:
            if ACCESSION_RE.match(part):
                return part.split("-")[0]
        return parts[1] if len(parts) > 1 else pid
    if ACCESSION_RE.match(pid):
        return pid.split("-")[0]
    return pid


def is_accession(text: str) -> bool:
    return bool(text) and bool(ACCESSION_RE.match(text.strip()))


# ----------------------------------------------------------------------
# FASTA
# ----------------------------------------------------------------------
def parse_fasta(text: str) -> Dict[str, ProteinRecord]:
    """
    Parse FASTA text into ``{accession: ProteinRecord}``. UniProt-style
    headers (``>sp|P02765|FETUA_HUMAN Alpha-2-HS-glycoprotein OS=Homo sapiens
    OX=9606 GN=AHSG``) are decomposed; plain headers use the first token
    as the key.
    """
    records: Dict[str, ProteinRecord] = {}
    header = None
    chunks: List[str] = []

    def flush():
        if header is None:
            return
        seq = "".join(chunks).replace(" ", "").upper()
        first = header.split()[0]
        acc = extract_accession(first)
        desc = header[len(first) :].strip()
        name = re.split(r"\s(?:OS|OX|GN|PE|SV)=", desc)[0].strip() if desc else ""
        os_m = re.search(r"OS=(.+?)(?:\s[A-Z]{2}=|$)", desc)
        gn_m = re.search(r"GN=(\S+)", desc)
        rec = ProteinRecord(
            accession=acc,
            sequence=seq,
            name=name,
            organism=os_m.group(1).strip() if os_m else "",
            gene=gn_m.group(1) if gn_m else "",
            source="fasta",
        )
        records[acc] = rec
        if first != acc:
            records.setdefault(first, rec)

    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    flush()
    return records


def load_fasta(path: str) -> Dict[str, ProteinRecord]:
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        return parse_fasta(f.read())


# ----------------------------------------------------------------------
# Persistent cache
# ----------------------------------------------------------------------
def _cache_path() -> str:
    return str(meroPy.get_app_data_dir() / SEQUENCE_CACHE_FILENAME)


def _read_cache() -> Dict[str, dict]:
    path = _cache_path()
    if not os.path.exists(path):
        return {}
    try:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def _write_cache(data: Dict[str, dict]) -> None:
    path = _cache_path()
    tmp = f"{path}.tmp"
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(data, f)
        os.replace(tmp, path)
    except Exception:
        pass


def _record_from_cache(acc: str) -> Optional[ProteinRecord]:
    entry = _read_cache().get(acc)
    if not entry or not entry.get("sequence"):
        return None
    return ProteinRecord(
        accession=acc,
        sequence=entry["sequence"],
        name=entry.get("name", ""),
        organism=entry.get("organism", ""),
        gene=entry.get("gene", ""),
        source="cache",
    )


def _store_in_cache(rec: ProteinRecord) -> None:
    data = _read_cache()
    data[rec.accession] = {
        "sequence": rec.sequence,
        "name": rec.name,
        "organism": rec.organism,
        "gene": rec.gene,
        "fetched_at": time.time(),
    }
    _write_cache(data)


# ----------------------------------------------------------------------
# UniProt REST
# ----------------------------------------------------------------------
def fetch_uniprot_sequence(acc: str, session=None) -> ProteinRecord:
    """
    Fetch ``acc`` from UniProt as FASTA. Raises ``LookupError`` for unknown
    accessions and ``ConnectionError`` for network problems.
    """
    acc = acc.strip()
    http = session or requests
    url = f"{UNIPROT_REST}/{acc}.fasta"
    try:
        resp = http.get(url, timeout=REQUEST_TIMEOUT)
    except requests.RequestException as e:
        raise ConnectionError(f"UniProt request failed: {e}") from e
    if resp.status_code == 404 or not resp.text.strip():
        raise LookupError(f"UniProt entry {acc} not found")
    if resp.status_code != 200:
        raise ConnectionError(f"UniProt returned HTTP {resp.status_code} for {acc}")
    recs = parse_fasta(resp.text)
    if not recs:
        raise LookupError(f"No FASTA record returned for {acc}")
    rec = next(iter(recs.values()))
    rec.accession = acc.split("-")[0]
    rec.source = "uniprot"
    return rec


def search_uniprot(
    query: str, organism: Optional[str] = None, limit: int = 15, session=None
) -> List[dict]:
    """
    Resolve a gene name / protein name to candidate accessions via the
    UniProt search endpoint. Returns a list of dicts with keys
    ``accession, gene, name, organism, length``.
    """
    http = session or requests
    q = query.strip()
    if not q:
        return []
    if is_accession(q):
        terms = [f"accession:{q.split('-')[0]}"]
    else:
        terms = [f"(gene_exact:{q} OR gene:{q} OR protein_name:{q})"]
    if organism:
        terms.append(f'organism_name:"{organism}"')
    params = {
        "query": " AND ".join(terms),
        "fields": "accession,gene_primary,protein_name,organism_name,length,reviewed",
        "format": "json",
        "size": str(limit),
    }
    try:
        resp = http.get(
            f"{UNIPROT_REST}/search", params=params, timeout=REQUEST_TIMEOUT
        )
    except requests.RequestException as e:
        raise ConnectionError(f"UniProt search failed: {e}") from e
    if resp.status_code != 200:
        raise ConnectionError(f"UniProt search returned HTTP {resp.status_code}")
    out = []
    for item in resp.json().get("results", []):
        genes = item.get("genes") or []
        gene = genes[0].get("geneName", {}).get("value", "") if genes else ""
        desc = item.get("proteinDescription", {})
        name = desc.get("recommendedName", {}).get("fullName", {}).get("value") or (
            desc.get("submissionNames") or [{}]
        )[0].get("fullName", {}).get("value", "")
        out.append(
            {
                "accession": item.get("primaryAccession", ""),
                "gene": gene,
                "name": name or "",
                "organism": item.get("organism", {}).get("scientificName", ""),
                "length": item.get("sequence", {}).get("length", 0),
                "reviewed": item.get("entryType", "").startswith("UniProtKB reviewed"),
            }
        )
    # Reviewed (Swiss-Prot) entries first.
    out.sort(key=lambda r: (not r["reviewed"], r["organism"]))
    return out


# ----------------------------------------------------------------------
# Resolver
# ----------------------------------------------------------------------
def get_protein_record(
    acc: str,
    fasta_records: Optional[Dict[str, ProteinRecord]] = None,
    allow_network: bool = True,
    session=None,
) -> ProteinRecord:
    """
    Resolve a sequence for ``acc`` (FASTA → cache → UniProt). Raises
    ``LookupError`` if the sequence cannot be obtained.
    """
    acc = extract_accession(acc)
    if fasta_records:
        rec = fasta_records.get(acc)
        if rec is not None:
            return rec
    rec = _record_from_cache(acc)
    if rec is not None:
        return rec
    if not allow_network:
        raise LookupError(f"Sequence for {acc} not available offline")
    rec = fetch_uniprot_sequence(acc, session=session)
    _store_in_cache(rec)
    return rec
