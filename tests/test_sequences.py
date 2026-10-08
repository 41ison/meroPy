import pytest

import meropy_sequences as seqs

FASTA = """>sp|P02765|FETUA_HUMAN Alpha-2-HS-glycoprotein OS=Homo sapiens OX=9606 GN=AHSG PE=1 SV=2
MKSLVLLLCLAQLWGCHSAPHGPGLIYRQPNCDDPETEEAALVAIDYINQNLPWGYKHTL
NQIDEVKVWPQQPSGELFEIEIDTLETTCHVLDPTPVARCSVRQLKEHAVEGDCDFQLLK
>MYPROT some description
ACDEFGHIK
LMNPQ
"""


def test_extract_accession():
    assert seqs.extract_accession("sp|P02765|FETUA_HUMAN") == "P02765"
    assert seqs.extract_accession("tr|A0A024R161|A0A024R161_HUMAN") == "A0A024R161"
    assert seqs.extract_accession("P00918-2") == "P00918"
    assert seqs.extract_accession("  Q9Y6K9 ") == "Q9Y6K9"
    assert seqs.extract_accession("MyProtein") == "MyProtein"
    assert seqs.extract_accession(None) == ""


def test_is_accession():
    assert seqs.is_accession("P00918")
    assert seqs.is_accession("A0A024R161")
    assert not seqs.is_accession("CA2")
    assert not seqs.is_accession("")


def test_parse_fasta():
    recs = seqs.parse_fasta(FASTA)
    assert "P02765" in recs
    rec = recs["P02765"]
    assert rec.name == "Alpha-2-HS-glycoprotein"
    assert rec.organism == "Homo sapiens"
    assert rec.gene == "AHSG"
    assert rec.sequence.startswith("MKSLVLLLCLAQ") and len(rec.sequence) == 120
    assert rec.source == "fasta"
    # Plain header, multi-line sequence
    assert recs["MYPROT"].sequence == "ACDEFGHIKLMNPQ"
    # The raw header token also resolves
    assert recs["sp|P02765|FETUA_HUMAN"] is rec


class _Resp:
    def __init__(self, status, text="", json=None):
        self.status_code = status
        self.text = text
        self._json = json

    def json(self):
        return self._json


class _Session:
    def __init__(self, resp):
        self.resp = resp
        self.calls = []

    def get(self, url, **kw):
        self.calls.append((url, kw))
        return self.resp


def test_fetch_uniprot_sequence_ok():
    session = _Session(_Resp(200, FASTA.split(">MYPROT")[0]))
    rec = seqs.fetch_uniprot_sequence("P02765", session=session)
    assert rec.accession == "P02765"
    assert rec.length == 120
    assert rec.source == "uniprot"
    assert session.calls[0][0].endswith("/P02765.fasta")


def test_fetch_uniprot_sequence_not_found():
    with pytest.raises(LookupError):
        seqs.fetch_uniprot_sequence("P99999", session=_Session(_Resp(404)))


def test_fetch_uniprot_sequence_http_error():
    with pytest.raises(ConnectionError):
        seqs.fetch_uniprot_sequence("P02765", session=_Session(_Resp(503, "x")))


def test_get_protein_record_prefers_fasta_then_cache(app_data_dir):
    fasta = seqs.parse_fasta(FASTA)
    rec = seqs.get_protein_record(
        "sp|P02765|FETUA_HUMAN", fasta_records=fasta, allow_network=False
    )
    assert rec.source == "fasta"

    # Not in FASTA, offline, nothing cached -> LookupError
    with pytest.raises(LookupError):
        seqs.get_protein_record("P00918", fasta_records=fasta, allow_network=False)

    # Network fetch populates the cache; a second call hits the cache.
    session = _Session(
        _Resp(
            200, ">sp|P00918|CAH2_HUMAN Carbonic anhydrase 2 OS=Homo sapiens\nMSHHWGY\n"
        )
    )
    rec = seqs.get_protein_record("P00918", session=session)
    assert rec.source == "uniprot" and rec.sequence == "MSHHWGY"
    rec2 = seqs.get_protein_record("P00918", allow_network=False)
    assert rec2.source == "cache" and rec2.sequence == "MSHHWGY"
    assert len(session.calls) == 1


def test_search_uniprot_parses_results():
    payload = {
        "results": [
            {
                "entryType": "UniProtKB unreviewed (TrEMBL)",
                "primaryAccession": "E5RK37",
                "organism": {"scientificName": "Homo sapiens"},
                "proteinDescription": {
                    "submissionNames": [{"fullName": {"value": "Carbonic anhydrase 2"}}]
                },
                "genes": [{"geneName": {"value": "CA2"}}],
                "sequence": {"length": 101},
            },
            {
                "entryType": "UniProtKB reviewed (Swiss-Prot)",
                "primaryAccession": "P00918",
                "organism": {"scientificName": "Homo sapiens"},
                "proteinDescription": {
                    "recommendedName": {"fullName": {"value": "Carbonic anhydrase 2"}}
                },
                "genes": [{"geneName": {"value": "CA2"}}],
                "sequence": {"length": 260},
            },
        ]
    }
    session = _Session(_Resp(200, json=payload))
    hits = seqs.search_uniprot("CA2", organism="Homo sapiens", session=session)
    assert [h["accession"] for h in hits] == ["P00918", "E5RK37"]  # reviewed first
    assert hits[0]["gene"] == "CA2" and hits[0]["length"] == 260
    query = session.calls[0][1]["params"]["query"]
    assert "gene_exact:CA2" in query and 'organism_name:"Homo sapiens"' in query


def test_search_uniprot_accession_query_uses_accession_field():
    session = _Session(_Resp(200, json={"results": []}))
    seqs.search_uniprot("P00918", session=session)
    assert session.calls[0][1]["params"]["query"] == "accession:P00918"
