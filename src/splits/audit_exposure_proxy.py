"""Reference-database similarity and potential exposure proxy audit (Checkpoint 3.3).

Strictly adheres to DEC-12 (Neutral Terminology):
  - Without official sequence-level snapshot lists of a protein language model's
    exact pretraining corpus, matching sequences against public NCBI / UniProt /
    UniParc / UniRef databases and published cutoff dates measures
    *reference-database similarity* and serves only as an indirect
    *potential exposure proxy*, NEVER as confirmed "pretraining leakage".

Queries lightweight public REST APIs only (no bulk database dumps, stdlib only):
  1. NCBI E-utilities esummary (nuccore & protein) across all cluster accessions
     to obtain exact public database creation/release dates.
  2. NCBI E-utilities efetch (rettype=ft) to resolve nuccore genome accessions
     to their exact Spike CDS protein_id.
  3. UniProtKB, UniParc, and UniRef REST API (https://rest.uniprot.org/) to
     obtain UniProtKB/UniParc first-public dates and UniRef100/90/50 cluster
     memberships.
  4. NGDC GWH public assembly API for GWHBAUP01000000 (RaTG15).

Outputs:
  - data/splits/exposure_proxy_v1.1.csv
  - data/splits/split_audit_summary_v1.1.json
  - logs/checkpoint3_3_exposure_proxy.log
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import logging
from pathlib import Path
import re
import sys
import time
from typing import Any, Mapping, Sequence
import urllib.error
import urllib.parse
import urllib.request

import yaml

from src.curation.inspect_sources import compute_sha256
from src.curation.schemas import (
    BENCHMARK_DATASET_COLUMNS,
    PROJECT_DATASET_VERSION,
    validate_columns,
)

USER_AGENT = "virus_coV_retrospective_benchmark_audit/1.1 (academic-research)"

# Published pLM pretraining database cutoffs (end-of-month inclusive, per split_config_v1.1.yaml)
PLM_REFERENCE_CUTOFFS: dict[str, dict[str, str]] = {
    "esm1b": {
        "model_label": "ESM-1b",
        "cutoff_date": "2018-03-31",
        "published_basis": "UniRef50 UR50/S 2018_03 (Rives et al., PNAS 2021)",
    },
    "prott5": {
        "model_label": "ProtT5-XL-U50",
        "cutoff_date": "2019-07-31",
        "published_basis": "BFD + UniRef50 2019 (Elnaggar et al., IEEE TPAMI 2022)",
    },
    "esm2": {
        "model_label": "ESM-2",
        "cutoff_date": "2021-04-30",
        "published_basis": "UniRef50/UniRef90 2021_04 (Lin et al., Science 2023)",
    },
}

# Explicit, traceable release-date metadata for non-NCBI / non-GWH accessions
# verified from the primary peer-reviewed paper in data/raw/
CURATED_NON_NCBI_RELEASE_DATES: dict[str, tuple[str, str]] = {
    # Chen et al., Cell 2025 (SRC-W15, DOI 10.1016/j.cell.2025.01.042, online 2025-02-18)
    # CNCB GenBase protein accession C_AA085194.1 (BtHKU5-CoV-2-441)
    "C_AA085194.1": ("2025-02-18", "cncb_genbase_publication_release_SRC-W15"),
}

EXPOSURE_PROXY_COLUMNS: tuple[str, ...] = (
    "unique_rbd_sequence_id",
    "virus_name",
    "reference_anchor_id",
    "binds_hACE2",
    "binds_hDPP4",
    "earliest_wetlab_pub_year",
    "representative_accession_id",
    "cluster_accessions",
    "resolved_spike_protein_accession",
    "ncbi_earliest_create_date",
    "uniprot_accession",
    "uniprot_first_public_date",
    "uniparc_id",
    "uniparc_first_seen_date",
    "uniref100_id",
    "uniref90_id",
    "uniref50_id",
    "uniref50_member_count",
    "earliest_public_db_date",
    "earliest_public_db_year",
    "earliest_public_db_source",
    "wetlab_post_2020_but_seq_pre_esm2",
    "exact_public_before_esm1b",
    "max_id_to_pre_esm1b_rbd",
    "exposure_proxy_tier_esm1b",
    "exact_public_before_prott5",
    "max_id_to_pre_prott5_rbd",
    "exposure_proxy_tier_prott5",
    "exact_public_before_esm2",
    "max_id_to_pre_esm2_rbd",
    "exposure_proxy_tier_esm2",
)


def normalize_iso_date(raw_value: str | None) -> str:
    """Normalize NCBI (YYYY/MM/DD), GWH (YYYY-MM-DD HH:MM:SS), or ISO date to YYYY-MM-DD."""
    if not raw_value:
        return ""
    cleaned = str(raw_value).strip()
    m = re.search(r"(\d{4})[-/](\d{2})[-/](\d{2})", cleaned)
    if not m:
        return ""
    return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"


def classify_accession_family(acc: str) -> str:
    """Classify a public database accession into NCBI nuccore/protein, NGDC GWH, or OTHER."""
    a = acc.strip()
    if not a:
        return "EMPTY"
    if a.startswith("GWH"):
        return "NGDC_GWH"
    if a.startswith("C_AA"):
        return "CNCB_GENBASE"
    if re.match(r"^(NC_|NM_|XM_)\d+", a) or re.match(r"^[A-Z]{2}\d{5,}(\.\d+)?$", a):
        return "NCBI_NUCCORE"
    if re.match(r"^(NP_|YP_|WP_|XP_)\d+", a) or re.match(r"^[A-Z]{3}\d{5,}(\.\d+)?$", a):
        return "NCBI_PROTEIN"
    return "OTHER"


def classify_exposure_tier(
    earliest_public_db_date: str,
    cutoff_date: str,
    max_identity_to_pre_cutoff: float,
) -> tuple[bool, str]:
    """Return (exact_public_before_cutoff, neutral DEC-12 exposure proxy tier).

    Tiers intentionally avoid claiming confirmed pretraining leakage and instead
    stratify by exact public-date precedence and reference-database similarity:
      - exact_pre_cutoff_public
      - post_cutoff_high_ref_similarity_ge80
      - post_cutoff_moderate_ref_similarity_50_80
      - post_cutoff_low_ref_similarity_lt50
    """
    if earliest_public_db_date and earliest_public_db_date <= cutoff_date:
        return True, "exact_pre_cutoff_public"
    if max_identity_to_pre_cutoff >= 0.80:
        return False, "post_cutoff_high_ref_similarity_ge80"
    if max_identity_to_pre_cutoff >= 0.50:
        return False, "post_cutoff_moderate_ref_similarity_50_80"
    return False, "post_cutoff_low_ref_similarity_lt50"


def _http_get_text(url: str, retries: int = 3, pause_sec: float = 0.5) -> str:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": USER_AGENT, "Accept": "application/json, text/plain"},
            )
            with urllib.request.urlopen(req, timeout=20) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_exc = exc
            time.sleep(pause_sec * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts for {url}: {last_exc}")


def _http_get_json(url: str, retries: int = 3) -> dict[str, Any]:
    return json.loads(_http_get_text(url, retries=retries))


def parse_ncbi_feature_table_spike_proteins(ft_text: str) -> dict[str, str]:
    """Parse NCBI feature table (rettype=ft) text to map nuccore base accession -> Spike protein_id."""
    result: dict[str, str] = {}
    current_base: str | None = None
    in_cds = False
    cds_gene = ""
    cds_product = ""
    cds_protein_id = ""
    cds_span = 0

    def flush_cds() -> None:
        nonlocal cds_gene, cds_product, cds_protein_id, cds_span
        if current_base and cds_protein_id:
            prod_l = cds_product.lower()
            gene_l = cds_gene.strip().lower()
            is_spike = (
                gene_l == "s"
                or "spike" in prod_l
                or "surface glycoprotein" in prod_l
                or prod_l in ("s protein", "s glycoprotein", "s")
            )
            # Prefer explicit Spike annotation; only record if not yet found
            if is_spike and current_base not in result:
                result[current_base] = cds_protein_id
        cds_gene = ""
        cds_product = ""
        cds_protein_id = ""
        cds_span = 0

    for raw_line in ft_text.splitlines():
        if raw_line.startswith(">Feature "):
            flush_cds()
            in_cds = False
            # e.g. ">Feature gb|MT726045.1|" or ">Feature ref|NC_014470.1|"
            m = re.search(r"\|([A-Za-z0-9_]+)(?:\.\d+)?\|", raw_line)
            if m:
                current_base = m.group(1)
            else:
                parts = raw_line.split()
                current_base = parts[1].split(".")[0] if len(parts) > 1 else None
            continue

        parts = raw_line.split("\t")
        if len(parts) >= 3 and parts[0] and parts[1] and parts[2]:
            # New feature header
            flush_cds()
            in_cds = parts[2].strip() == "CDS"
            continue

        if in_cds and len(parts) >= 5 and parts[3]:
            qual = parts[3].strip()
            val = parts[4].strip()
            if qual == "gene":
                cds_gene = val
            elif qual == "product":
                cds_product = val
            elif qual == "protein_id":
                # e.g. "gb|QTJ30153.1|" or "ref|YP_003858584.1|"
                m = re.search(r"\|([^|]+)\|", val)
                cds_protein_id = m.group(1) if m else val

    flush_cds()
    return result


def fetch_ncbi_esummary_dates(
    accessions: Sequence[str], db: str, logger: logging.Logger
) -> dict[str, dict[str, str]]:
    """Batch-fetch NCBI createdate/updatedate/accessionversion via esummary."""
    unique_accs = sorted({a.strip() for a in accessions if a.strip()})
    if not unique_accs:
        return {}
    out: dict[str, dict[str, str]] = {}
    batch_size = 40
    for i in range(0, len(unique_accs), batch_size):
        chunk = unique_accs[i : i + batch_size]
        ids_param = urllib.parse.quote(",".join(chunk))
        url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            f"?db={db}&id={ids_param}&retmode=json"
        )
        data = _http_get_json(url)
        res = data.get("result", {})
        for uid in res.get("uids", []):
            item = res.get(uid, {})
            accver = str(item.get("accessionversion", "")).strip()
            base = accver.split(".")[0]
            info = {
                "accessionversion": accver,
                "createdate": normalize_iso_date(item.get("createdate", "")),
                "updatedate": normalize_iso_date(item.get("updatedate", "")),
                "title": str(item.get("title", "")).strip(),
            }
            if accver:
                out[accver] = info
            if base:
                out[base] = info
        time.sleep(0.35)
    logger.info("NCBI esummary (%s): fetched metadata for %d query accessions.", db, len(unique_accs))
    return out


def fetch_nuccore_spike_protein_map(
    nuccore_accessions: Sequence[str], logger: logging.Logger
) -> dict[str, str]:
    """Batch-fetch NCBI feature tables (rettype=ft) to map nuccore base -> Spike protein_id."""
    unique_accs = sorted({a.strip() for a in nuccore_accessions if a.strip()})
    if not unique_accs:
        return {}
    mapping: dict[str, str] = {}
    batch_size = 25
    for i in range(0, len(unique_accs), batch_size):
        chunk = unique_accs[i : i + batch_size]
        ids_param = urllib.parse.quote(",".join(chunk))
        url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={ids_param}&rettype=ft&retmode=text"
        )
        ft_text = _http_get_text(url)
        mapping.update(parse_ncbi_feature_table_spike_proteins(ft_text))
        time.sleep(0.35)
    logger.info(
        "NCBI feature table (nuccore->Spike protein_id): resolved %d/%d nucleotide accessions.",
        len(mapping),
        len(unique_accs),
    )
    return mapping


def fetch_ngdc_gwh_release_date(accession: str, logger: logging.Logger) -> str:
    """Query NGDC GWH public assembly REST API for official releaseTime."""
    url = f"https://ngdc.cncb.ac.cn/gwh/api/public/assembly/{urllib.parse.quote(accession)}"
    data = _http_get_json(url)
    dt = normalize_iso_date(data.get("releaseTime", ""))
    logger.info("NGDC GWH API %s -> releaseTime=%s", accession, dt)
    return dt


def fetch_uniprot_and_uniref_metadata(
    protein_accessions: Sequence[str], logger: logging.Logger
) -> dict[str, dict[str, Any]]:
    """Batch-query UniProtKB, UniRef, and UniParc REST APIs for Spike protein accessions."""
    unique_prots = sorted({p.strip() for p in protein_accessions if p.strip()})
    cache: dict[str, dict[str, Any]] = {
        pacc: {
            "uniprot_accession": "",
            "uniprot_first_public_date": "",
            "uniparc_id": "",
            "uniparc_first_seen_date": "",
            "uniref100_id": "",
            "uniref90_id": "",
            "uniref50_id": "",
            "uniref50_member_count": "",
        }
        for pacc in unique_prots
    }

    # Build lookup maps from base/versioned protein IDs back to our query accessions
    base_to_paccs: dict[str, list[str]] = collections.defaultdict(list)
    for pacc in unique_prots:
        base_to_paccs[pacc].append(pacc)
        base_to_paccs[pacc.split(".")[0]].append(pacc)

    # 1. Batch UniProtKB search (20 accessions per OR-query -> ~5 HTTP calls total)
    batch_size = 20
    matched_uniprot_to_paccs: dict[str, set[str]] = collections.defaultdict(set)
    for i in range(0, len(unique_prots), batch_size):
        chunk = unique_prots[i : i + batch_size]
        clauses: list[str] = []
        for pacc in chunk:
            base = pacc.split(".")[0]
            if pacc.startswith(("YP_", "NP_", "WP_", "XP_")):
                clauses.append(f"xref:refseq-{pacc}")
                clauses.append(f"xref:refseq-{base}")
            else:
                clauses.append(f"xref:embl-{base}")
        q = " OR ".join(sorted(set(clauses)))
        url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + urllib.parse.quote(q)
            + "&fields=accession,date_created,xref_embl,xref_refseq&format=json&size=500"
        )
        try:
            hits = _http_get_json(url).get("results", [])
        except Exception as exc:
            logger.warning("UniProtKB batch %d warning: %s", i // batch_size + 1, exc)
            hits = []

        for h in hits:
            uacc = str(h.get("primaryAccession", "")).strip()
            udt = normalize_iso_date(h.get("entryAudit", {}).get("firstPublicDate", ""))
            # Extract all referenced EMBL protein IDs and RefSeq IDs on this UniProt entry
            entry_ids: set[str] = set()
            for xref in h.get("uniProtKBCrossReferences", []):
                db = str(xref.get("database", ""))
                xid = str(xref.get("id", "")).strip()
                if db == "RefSeq" and xid:
                    entry_ids.add(xid)
                    entry_ids.add(xid.split(".")[0])
                elif db == "EMBL":
                    for prop in xref.get("properties", []):
                        if prop.get("key") == "ProteinId":
                            pid = str(prop.get("value", "")).strip()
                            if pid and pid != "-":
                                entry_ids.add(pid)
                                entry_ids.add(pid.split(".")[0])
            for eid in entry_ids:
                for pacc in base_to_paccs.get(eid, []):
                    existing_dt = cache[pacc]["uniprot_first_public_date"] or "9999-99-99"
                    cand_dt = udt or "9999-99-99"
                    if not cache[pacc]["uniprot_accession"] or cand_dt < existing_dt:
                        cache[pacc]["uniprot_accession"] = uacc
                        cache[pacc]["uniprot_first_public_date"] = udt
                    matched_uniprot_to_paccs[uacc].add(pacc)
        time.sleep(0.2)

    # 2. Batch UniRef search for matched UniProtKB accessions (15 per OR-query)
    uniprot_accs = sorted(matched_uniprot_to_paccs.keys())
    logger.info(
        "UniProtKB batch lookup matched %d/%d Spike proteins (%d UniProt entries); querying UniRef...",
        sum(1 for v in cache.values() if v["uniprot_accession"]),
        len(unique_prots),
        len(uniprot_accs),
    )
    for i in range(0, len(uniprot_accs), 15):
        chunk = uniprot_accs[i : i + 15]
        q = " OR ".join(f"uniprot_id:{u}" for u in chunk)
        url = (
            "https://rest.uniprot.org/uniref/search?query="
            + urllib.parse.quote(q)
            + "&format=json&size=500"
        )
        try:
            ur_hits = _http_get_json(url).get("results", [])
        except Exception as exc:
            logger.warning("UniRef batch %d warning: %s", i // 15 + 1, exc)
            ur_hits = []
        for ur in ur_hits:
            etype = str(ur.get("entryType", "")).strip()
            uid_val = str(ur.get("id", "")).strip()
            mcount = str(ur.get("memberCount", ""))
            # Match back to members listed on the UniRef summary (seedId + representativeMember + members)
            member_uaccs: set[str] = set()
            rep_m = ur.get("representativeMember", {})
            if rep_m.get("accessions"):
                member_uaccs.update(str(x) for x in rep_m["accessions"])
            for m in ur.get("members", []):
                if isinstance(m, str):
                    member_uaccs.add(m)
            # Only those in our chunk
            hit_uaccs = member_uaccs & set(chunk)
            # Note: UniRef search summary may truncate full members list for large clusters (>10),
            # so if a cluster didn't list a chunk member explicitly, we will fill remaining individually below.
            for uacc in hit_uaccs:
                for pacc in matched_uniprot_to_paccs[uacc]:
                    if cache[pacc]["uniprot_accession"] != uacc:
                        continue
                    if etype == "UniRef100" and not cache[pacc]["uniref100_id"]:
                        cache[pacc]["uniref100_id"] = uid_val
                    elif etype == "UniRef90" and not cache[pacc]["uniref90_id"]:
                        cache[pacc]["uniref90_id"] = uid_val
                    elif etype == "UniRef50" and not cache[pacc]["uniref50_id"]:
                        cache[pacc]["uniref50_id"] = uid_val
                        cache[pacc]["uniref50_member_count"] = mcount
        time.sleep(0.2)

    # 2b. Targeted UniRef fallback for any UniProtKB-matched protein missing UniRef50/90/100
    missing_ur_uaccs = sorted(
        {
            rec["uniprot_accession"]
            for rec in cache.values()
            if rec["uniprot_accession"]
            and not (rec["uniref100_id"] and rec["uniref90_id"] and rec["uniref50_id"])
        }
    )
    if missing_ur_uaccs:
        logger.info(
            "Querying exact UniRef cluster IDs for %d remaining UniProt entries...",
            len(missing_ur_uaccs),
        )
        for uacc in missing_ur_uaccs:
            url = (
                "https://rest.uniprot.org/uniref/search?query="
                + urllib.parse.quote(f"uniprot_id:{uacc}")
                + "&format=json&size=5"
            )
            try:
                ur_hits = _http_get_json(url).get("results", [])
            except Exception as exc:
                logger.warning("UniRef single lookup warning for %s: %s", uacc, exc)
                ur_hits = []
            for ur in ur_hits:
                etype = str(ur.get("entryType", "")).strip()
                uid_val = str(ur.get("id", "")).strip()
                mcount = str(ur.get("memberCount", ""))
                for pacc in matched_uniprot_to_paccs[uacc]:
                    if cache[pacc]["uniprot_accession"] != uacc:
                        continue
                    if etype == "UniRef100":
                        cache[pacc]["uniref100_id"] = uid_val
                    elif etype == "UniRef90":
                        cache[pacc]["uniref90_id"] = uid_val
                    elif etype == "UniRef50":
                        cache[pacc]["uniref50_id"] = uid_val
                        cache[pacc]["uniref50_member_count"] = mcount
            time.sleep(0.1)

    # 3. Batch UniParc search for proteins absent from UniProtKB
    unmatched_prots = [p for p in unique_prots if not cache[p]["uniprot_accession"]]
    if unmatched_prots:
        logger.info(
            "Querying UniParc archive dates for %d Spike proteins absent from UniProtKB...",
            len(unmatched_prots),
        )
        for i in range(0, len(unmatched_prots), 15):
            chunk = unmatched_prots[i : i + 15]
            q = " OR ".join(chunk)
            url = (
                "https://rest.uniprot.org/uniparc/search?query="
                + urllib.parse.quote(q)
                + "&format=json&size=200"
            )
            try:
                upc_hits = _http_get_json(url).get("results", [])
            except Exception as exc:
                logger.warning("UniParc batch %d warning: %s", i // 15 + 1, exc)
                upc_hits = []
            for h in upc_hits:
                upi = str(h.get("uniParcId", "")).strip()
                odt = normalize_iso_date(h.get("oldestCrossRefCreated", ""))
                # Match via crossReferences or query individually if summary omits xrefs
                xref_ids: set[str] = set()
                for xr in h.get("uniParcCrossReferences", []):
                    xid = str(xr.get("id", "")).strip()
                    if xid:
                        xref_ids.add(xid)
                        xref_ids.add(xid.split(".")[0])
                for xid in xref_ids:
                    for pacc in base_to_paccs.get(xid, []):
                        if pacc in chunk and not cache[pacc]["uniparc_id"]:
                            cache[pacc]["uniparc_id"] = upi
                            cache[pacc]["uniparc_first_seen_date"] = odt
            # Fallback single query for any chunk item not matched via xrefs
            for pacc in chunk:
                if cache[pacc]["uniparc_id"]:
                    continue
                try:
                    s_url = (
                        "https://rest.uniprot.org/uniparc/search?query="
                        + urllib.parse.quote(pacc)
                        + "&format=json&size=2"
                    )
                    s_hits = _http_get_json(s_url).get("results", [])
                    if s_hits:
                        best = sorted(
                            s_hits,
                            key=lambda x: normalize_iso_date(x.get("oldestCrossRefCreated", ""))
                            or "9999-99-99",
                        )[0]
                        cache[pacc]["uniparc_id"] = str(best.get("uniParcId", "")).strip()
                        cache[pacc]["uniparc_first_seen_date"] = normalize_iso_date(
                            best.get("oldestCrossRefCreated", "")
                        )
                except Exception as exc:
                    logger.warning("UniParc single lookup warning for %s: %s", pacc, exc)
                time.sleep(0.08)
            time.sleep(0.15)

    n_up = sum(1 for v in cache.values() if v["uniprot_accession"])
    n_upc = sum(1 for v in cache.values() if (not v["uniprot_accession"] and v["uniparc_id"]))
    n_ur50 = sum(1 for v in cache.values() if v["uniref50_id"])
    logger.info(
        "UniProt/UniParc/UniRef lookup complete for %d Spike proteins: "
        "UniProtKB=%d, UniParc-only=%d, UniRef50=%d.",
        len(unique_prots),
        n_up,
        n_upc,
        n_ur50,
    )
    return cache


def _pair_key(ua: str, ub: str) -> tuple[str, str]:
    return (ua, ub) if ua < ub else (ub, ua)


def build_exposure_proxy_table(
    benchmark_rows: Sequence[Mapping[str, str]],
    duplicate_mapping_rows: Sequence[Mapping[str, str]],
    pairwise_rows: Sequence[Mapping[str, str]],
    ncbi_dates_by_acc: Mapping[str, Mapping[str, str]],
    nuccore_to_spike: Mapping[str, str],
    uniprot_by_protein: Mapping[str, Mapping[str, Any]],
    ngdc_dates_by_acc: Mapping[str, str],
) -> list[dict[str, str]]:
    """Assemble the complete 87-row DEC-12 exposure proxy table (pure offline logic)."""
    # Collect all cluster accessions per unique_rbd_sequence_id
    accs_by_uid: dict[str, set[str]] = collections.defaultdict(set)
    for d in duplicate_mapping_rows:
        uid = str(d["unique_rbd_sequence_id"]).strip()
        acc = str(d.get("accession_id", "")).strip()
        if acc:
            accs_by_uid[uid].add(acc)

    # Pairwise identity lookup
    pid_lookup: dict[tuple[str, str], float] = {}
    for pw in pairwise_rows:
        ua = str(pw["uid_a"]).strip()
        ub = str(pw["uid_b"]).strip()
        pid_lookup[_pair_key(ua, ub)] = float(pw["identity_max_len"])

    # Pass 1: resolve earliest public DB date and UniProt/UniRef metadata for every UID
    interim: list[dict[str, Any]] = []
    for raw in sorted(
        benchmark_rows, key=lambda r: str(r["unique_rbd_sequence_id"]).strip()
    ):
        uid = str(raw["unique_rbd_sequence_id"]).strip()
        rep_acc = str(raw["representative_accession_id"]).strip()
        all_accs = sorted(accs_by_uid[uid] | ({rep_acc} if rep_acc else set()))

        # Resolve candidate Spike protein accessions across cluster
        spike_prots: list[str] = []
        for acc in all_accs:
            fam = classify_accession_family(acc)
            if fam == "NCBI_PROTEIN":
                spike_prots.append(acc)
            elif fam == "NCBI_NUCCORE":
                base = acc.split(".")[0]
                if base in nuccore_to_spike:
                    spike_prots.append(nuccore_to_spike[base])
        # Deduplicate preserving deterministic order (prefer rep_acc protein first)
        seen_p: set[str] = set()
        ordered_prots: list[str] = []
        for p in spike_prots:
            if p not in seen_p:
                seen_p.add(p)
                ordered_prots.append(p)

        # Earliest NCBI date across all cluster accessions + resolved Spike proteins
        ncbi_candidates: list[tuple[str, str]] = []
        for acc in list(all_accs) + ordered_prots:
            info = ncbi_dates_by_acc.get(acc) or ncbi_dates_by_acc.get(acc.split(".")[0])
            if info and info.get("createdate"):
                ncbi_candidates.append((info["createdate"], f"ncbi:{info.get('accessionversion') or acc}"))
        ncbi_earliest_date = min(d for d, _ in ncbi_candidates) if ncbi_candidates else ""

        # Best UniProt / UniParc / UniRef record across resolved Spike proteins
        best_up: dict[str, Any] = {}
        chosen_prot = ordered_prots[0] if ordered_prots else ""
        for p in ordered_prots:
            meta = uniprot_by_protein.get(p)
            if not meta:
                continue
            if meta.get("uniprot_accession"):
                best_up = dict(meta)
                chosen_prot = p
                break
            if not best_up and meta.get("uniparc_id"):
                best_up = dict(meta)
                chosen_prot = p

        # Collect all candidate public dates with explicit provenance
        date_candidates: list[tuple[str, str]] = []
        if ncbi_candidates:
            earliest_ncbi = min(ncbi_candidates, key=lambda x: x[0])
            date_candidates.append(earliest_ncbi)
        if best_up.get("uniprot_first_public_date"):
            date_candidates.append(
                (best_up["uniprot_first_public_date"], f"uniprot:{best_up['uniprot_accession']}")
            )
        if best_up.get("uniparc_first_seen_date"):
            date_candidates.append(
                (best_up["uniparc_first_seen_date"], f"uniparc:{best_up['uniparc_id']}")
            )
        for acc in all_accs:
            if acc in ngdc_dates_by_acc and ngdc_dates_by_acc[acc]:
                date_candidates.append((ngdc_dates_by_acc[acc], f"ngdc_gwh:{acc}"))
            if acc in CURATED_NON_NCBI_RELEASE_DATES:
                dt, src = CURATED_NON_NCBI_RELEASE_DATES[acc]
                date_candidates.append((dt, src))

        if date_candidates:
            earliest_date, earliest_src = min(date_candidates, key=lambda x: x[0])
            earliest_year = earliest_date[:4]
        else:
            earliest_date, earliest_src, earliest_year = "", "unresolved", ""

        interim.append(
            {
                "raw": raw,
                "uid": uid,
                "rep_acc": rep_acc,
                "all_accs": all_accs,
                "chosen_prot": chosen_prot,
                "ncbi_earliest_date": ncbi_earliest_date,
                "best_up": best_up,
                "earliest_date": earliest_date,
                "earliest_year": earliest_year,
                "earliest_src": earliest_src,
            }
        )

    # Pass 2: compute exact pre-cutoff status & max similarity to pre-cutoff public RBDs
    pre_cutoff_uids: dict[str, set[str]] = {}
    for model_key, mcfg in PLM_REFERENCE_CUTOFFS.items():
        cutoff = mcfg["cutoff_date"]
        pre_cutoff_uids[model_key] = {
            item["uid"]
            for item in interim
            if item["earliest_date"] and item["earliest_date"] <= cutoff
        }

    rows: list[dict[str, str]] = []
    for item in interim:
        uid = item["uid"]
        raw = item["raw"]
        best_up = item["best_up"]
        earliest_date = item["earliest_date"]
        wetlab_year = int(str(raw["earliest_publication_year"]).strip())

        row: dict[str, str] = {
            "unique_rbd_sequence_id": uid,
            "virus_name": str(raw["virus_name"]).strip(),
            "reference_anchor_id": str(raw["reference_anchor_id"]).strip(),
            "binds_hACE2": str(raw["binds_hACE2"]).strip(),
            "binds_hDPP4": str(raw["binds_hDPP4"]).strip(),
            "earliest_wetlab_pub_year": str(wetlab_year),
            "representative_accession_id": item["rep_acc"],
            "cluster_accessions": ";".join(item["all_accs"]),
            "resolved_spike_protein_accession": item["chosen_prot"],
            "ncbi_earliest_create_date": item["ncbi_earliest_date"],
            "uniprot_accession": str(best_up.get("uniprot_accession", "")),
            "uniprot_first_public_date": str(best_up.get("uniprot_first_public_date", "")),
            "uniparc_id": str(best_up.get("uniparc_id", "")),
            "uniparc_first_seen_date": str(best_up.get("uniparc_first_seen_date", "")),
            "uniref100_id": str(best_up.get("uniref100_id", "")),
            "uniref90_id": str(best_up.get("uniref90_id", "")),
            "uniref50_id": str(best_up.get("uniref50_id", "")),
            "uniref50_member_count": str(best_up.get("uniref50_member_count", "")),
            "earliest_public_db_date": earliest_date,
            "earliest_public_db_year": item["earliest_year"],
            "earliest_public_db_source": item["earliest_src"],
        }

        for model_key, mcfg in PLM_REFERENCE_CUTOFFS.items():
            cutoff = mcfg["cutoff_date"]
            pre_set = pre_cutoff_uids[model_key]
            if uid in pre_set:
                max_id = 1.0
            elif pre_set:
                max_id = max(pid_lookup[_pair_key(uid, p)] for p in pre_set)
            else:
                max_id = 0.0
            exact_pre, tier = classify_exposure_tier(earliest_date, cutoff, max_id)
            row[f"exact_public_before_{model_key}"] = "True" if exact_pre else "False"
            row[f"max_id_to_pre_{model_key}_rbd"] = f"{max_id:.6f}"
            row[f"exposure_proxy_tier_{model_key}"] = tier

        row["wetlab_post_2020_but_seq_pre_esm2"] = (
            "True"
            if (wetlab_year >= 2021 and row["exact_public_before_esm2"] == "True")
            else "False"
        )
        rows.append(row)

    return rows


def aggregate_gate3_summary(
    exposure_rows: Sequence[Mapping[str, str]],
    similarity_summary: Mapping[str, Any],
    split_manifest: Mapping[str, Any],
    leakage_audit: Mapping[str, Any],
    split_tables: Mapping[str, Sequence[Mapping[str, str]]],
    config: Mapping[str, Any],
) -> dict[str, Any]:
    """Build unified Gate 3 audit summary JSON across Checkpoints 3.1, 3.2, and 3.3."""
    exp_by_uid = {r["unique_rbd_sequence_id"]: r for r in exposure_rows}
    n_total = len(exposure_rows)

    # Global exposure proxy counts across all 87 RBDs & per receptor binary subset
    def summarize_subset(uids: Sequence[str]) -> dict[str, Any]:
        sub = [exp_by_uid[u] for u in uids]
        out: dict[str, Any] = {
            "n_sequences": len(sub),
            "n_resolved_public_date": sum(1 for r in sub if r["earliest_public_db_date"]),
            "n_uniprotkb_matched": sum(1 for r in sub if r["uniprot_accession"]),
            "n_uniparc_only_matched": sum(
                1 for r in sub if (not r["uniprot_accession"] and r["uniparc_id"])
            ),
            "n_uniref50_matched": sum(1 for r in sub if r["uniref50_id"]),
            "n_wetlab_post_2020_but_seq_pre_esm2": sum(
                1 for r in sub if r["wetlab_post_2020_but_seq_pre_esm2"] == "True"
            ),
            "by_plm_cutoff": {},
        }
        for mkey, mcfg in PLM_REFERENCE_CUTOFFS.items():
            tiers = collections.Counter(r[f"exposure_proxy_tier_{mkey}"] for r in sub)
            n_exact = sum(1 for r in sub if r[f"exact_public_before_{mkey}"] == "True")
            out["by_plm_cutoff"][mkey] = {
                "model_label": mcfg["model_label"],
                "cutoff_date": mcfg["cutoff_date"],
                "n_exact_pre_cutoff_public": n_exact,
                "frac_exact_pre_cutoff_public": round(n_exact / len(sub), 4) if sub else 0.0,
                "tier_counts": dict(sorted(tiers.items())),
            }
        return out

    all_uids = [r["unique_rbd_sequence_id"] for r in exposure_rows]
    hace2_uids = [r["unique_rbd_sequence_id"] for r in exposure_rows if r["binds_hACE2"] in ("0", "1")]
    hdpp4_uids = [r["unique_rbd_sequence_id"] for r in exposure_rows if r["binds_hDPP4"] in ("0", "1")]

    # Test-set exposure breakdown for temporal and clade-held-out protocols (key diagnostic!)
    test_partition_exposure: dict[str, Any] = {}
    for proto in ("temporal", "clade_held_out"):
        by_key: dict[tuple[str, str, str], set[str]] = collections.defaultdict(set)
        for row in split_tables.get(proto, []):
            if row["role"] == "test":
                by_key[(row["variant"], row["target_receptor"], row["fold_id"])].add(
                    row["unique_rbd_sequence_id"]
                )
        for (variant, target, fold_id), tuids in sorted(by_key.items()):
            label = f"{proto}/{variant}/{target}/{fold_id}"
            sub_summary = summarize_subset(sorted(tuids))
            test_partition_exposure[label] = {
                "n_test": sub_summary["n_sequences"],
                "n_wetlab_post_2020_but_seq_pre_esm2": sub_summary[
                    "n_wetlab_post_2020_but_seq_pre_esm2"
                ],
                "esm1b_exact_pre_cutoff": sub_summary["by_plm_cutoff"]["esm1b"][
                    "n_exact_pre_cutoff_public"
                ],
                "prott5_exact_pre_cutoff": sub_summary["by_plm_cutoff"]["prott5"][
                    "n_exact_pre_cutoff_public"
                ],
                "esm2_exact_pre_cutoff": sub_summary["by_plm_cutoff"]["esm2"][
                    "n_exact_pre_cutoff_public"
                ],
                "esm2_tier_counts": sub_summary["by_plm_cutoff"]["esm2"]["tier_counts"],
            }

    return {
        "dataset_version": str(config["dataset"]["version"]),
        "gate3_ready_for_review": bool(
            leakage_audit["all_leakage_checks_passed"]
            and all(bool(r["earliest_public_db_date"]) for r in exposure_rows)
        ),
        "terminology_compliance": {
            "rule": "DEC-12",
            "allowed_descriptors": [
                "reference-database similarity",
                "potential exposure proxy",
            ],
            "confirmed_pretraining_leakage_claimed": False,
            "note": (
                "Public NCBI/UniProt/UniParc/UniRef dates and sequence similarity provide an "
                "indirect potential exposure proxy relative to published pLM cutoffs; they do "
                "not constitute proof of exact checkpoint pretraining membership without "
                "official snapshot manifests."
            ),
        },
        "checkpoint3_1_similarity_overview": {
            "n_unique_rbds": n_total,
            "n_unique_pairs": similarity_summary["n_unique_pairs"],
            "nearest_neighbor_identity_stats": similarity_summary[
                "nearest_neighbor_identity_stats"
            ],
        },
        "checkpoint3_2_split_leakage_overview": {
            "total_folds_audited": leakage_audit["total_folds_audited"],
            "folds_by_protocol": split_manifest["folds_by_protocol"],
            "infeasible_protocols": split_manifest["infeasible_protocols"],
            "violations_count": leakage_audit["violations_count"],
            "reproducibility_verified": leakage_audit["reproducibility_verified"],
            "all_leakage_checks_passed": leakage_audit["all_leakage_checks_passed"],
            "protocol_homology_exposure_summary": leakage_audit[
                "protocol_homology_exposure_summary"
            ],
        },
        "checkpoint3_3_reference_db_exposure_proxy": {
            "plm_reference_cutoffs": PLM_REFERENCE_CUTOFFS,
            "all_87_rbds": summarize_subset(all_uids),
            "hACE2_binary_47": summarize_subset(hace2_uids),
            "hDPP4_binary_76": summarize_subset(hdpp4_uids),
            "test_partition_exposure": test_partition_exposure,
        },
    }


def _configure_logging(log_file: Path | None) -> logging.Logger:
    logger = logging.getLogger("splits.audit_exposure_proxy")
    logger.setLevel(logging.INFO)
    for handler in list(logger.handlers):
        handler.close()
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(formatter)
    logger.addHandler(sh)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(formatter)
        logger.addHandler(fh)
    return logger


def _close_file_handlers(logger: logging.Logger) -> None:
    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            handler.close()
            logger.removeHandler(handler)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Audit reference-database similarity and potential exposure proxy (DEC-12) "
            "via lightweight NCBI/UniProt/UniParc/UniRef/NGDC REST APIs."
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path(f"data/splits/split_config_{PROJECT_DATASET_VERSION}.yaml"),
    )
    parser.add_argument(
        "--splits-dir",
        type=Path,
        default=Path("data/splits"),
    )
    parser.add_argument(
        "--exposure-out",
        type=Path,
        default=Path(f"data/splits/exposure_proxy_{PROJECT_DATASET_VERSION}.csv"),
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path(f"data/splits/split_audit_summary_{PROJECT_DATASET_VERSION}.json"),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        default=Path("logs/checkpoint3_3_exposure_proxy.log"),
    )
    parser.add_argument(
        "--reuse-exposure-csv",
        action="store_true",
        help="Reuse existing --exposure-out CSV instead of querying live REST APIs (rebuilds summary JSON offline).",
    )
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args(argv)
    logger = _configure_logging(args.log_file)

    try:
        if not args.allow_overwrite:
            check_paths = (
                (args.summary_out,)
                if args.reuse_exposure_csv
                else (args.exposure_out, args.summary_out)
            )
            existing = [p for p in check_paths if p.exists()]
            if existing:
                raise FileExistsError(
                    "Refusing to overwrite existing Checkpoint 3.3 file(s) without --allow-overwrite: "
                    + ", ".join(str(p) for p in existing)
                )

        config = yaml.safe_load(args.config.read_text(encoding="utf-8"))
        v = str(config["dataset"]["version"])

        if args.reuse_exposure_csv:
            with args.exposure_out.open("r", encoding="utf-8", newline="") as f:
                r = csv.DictReader(f)
                if r.fieldnames is None or validate_columns(
                    r.fieldnames, EXPOSURE_PROXY_COLUMNS
                ):
                    raise ValueError(f"Invalid exposure proxy CSV schema: {args.exposure_out}")
                exposure_rows = list(r)
            logger.info(
                "Reusing %d verified rows from existing %s.",
                len(exposure_rows),
                args.exposure_out,
            )
        else:
            bench_path = Path(config["dataset"]["benchmark_csv"])
            dup_path = Path(config["dataset"]["duplicate_mapping_csv"])
            pw_path = Path(config["sequence_similarity_clustering"]["pairwise_identity_csv"])

            with bench_path.open("r", encoding="utf-8", newline="") as f:
                r = csv.DictReader(f)
                if r.fieldnames is None or validate_columns(r.fieldnames, BENCHMARK_DATASET_COLUMNS):
                    raise ValueError(f"Invalid benchmark CSV schema: {bench_path}")
                bench_rows = list(r)
            with dup_path.open("r", encoding="utf-8", newline="") as f:
                dup_rows = list(csv.DictReader(f))
            with pw_path.open("r", encoding="utf-8", newline="") as f:
                pw_rows = list(csv.DictReader(f))

            # Collect all unique accessions across benchmark & duplicate mapping
            bench_uids = {str(r["unique_rbd_sequence_id"]).strip() for r in bench_rows}
            all_accs: set[str] = set()
            for r in bench_rows:
                a = str(r["representative_accession_id"]).strip()
                if a:
                    all_accs.add(a)
            for d in dup_rows:
                if str(d["unique_rbd_sequence_id"]).strip() in bench_uids:
                    a = str(d.get("accession_id", "")).strip()
                    if a:
                        all_accs.add(a)

            nuc_accs = [a for a in all_accs if classify_accession_family(a) == "NCBI_NUCCORE"]
            prot_accs = [a for a in all_accs if classify_accession_family(a) == "NCBI_PROTEIN"]
            gwh_accs = [a for a in all_accs if classify_accession_family(a) == "NGDC_GWH"]

            logger.info(
                "Starting Checkpoint 3.3 lightweight REST audit across %d unique RBDs "
                "(%d nuccore, %d protein, %d NGDC GWH accessions).",
                len(bench_rows),
                len(nuc_accs),
                len(prot_accs),
                len(gwh_accs),
            )

            # 1. NCBI nuccore dates + Spike protein_ids
            ncbi_dates: dict[str, dict[str, str]] = {}
            ncbi_dates.update(fetch_ncbi_esummary_dates(nuc_accs, "nuccore", logger))
            nuccore_to_spike = fetch_nuccore_spike_protein_map(nuc_accs, logger)

            # 2. NCBI protein dates (direct protein accessions + resolved nuccore Spike proteins)
            all_spike_prots = sorted(set(prot_accs) | set(nuccore_to_spike.values()))
            ncbi_dates.update(fetch_ncbi_esummary_dates(all_spike_prots, "protein", logger))

            # 3. NGDC GWH release dates
            ngdc_dates: dict[str, str] = {}
            for gacc in sorted(gwh_accs):
                ngdc_dates[gacc] = fetch_ngdc_gwh_release_date(gacc, logger)

            # 4. UniProtKB / UniParc / UniRef membership
            uniprot_map = fetch_uniprot_and_uniref_metadata(all_spike_prots, logger)

            # 5. Assemble exposure proxy table
            exposure_rows = build_exposure_proxy_table(
                bench_rows,
                dup_rows,
                pw_rows,
                ncbi_dates,
                nuccore_to_spike,
                uniprot_map,
                ngdc_dates,
            )

            # Write exposure_proxy CSV
            args.exposure_out.parent.mkdir(parents=True, exist_ok=True)
            with args.exposure_out.open("w", encoding="utf-8", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=EXPOSURE_PROXY_COLUMNS)
                writer.writeheader()
                writer.writerows(exposure_rows)

        # Load Phase 3 prior artifacts for unified Gate 3 summary
        sim_summary = json.loads(
            (args.splits_dir / f"similarity_summary_{v}.json").read_text(encoding="utf-8")
        )
        split_manifest = json.loads(
            (args.splits_dir / f"split_index_manifest_{v}.json").read_text(encoding="utf-8")
        )
        leakage_audit = json.loads(
            (args.splits_dir / f"split_leakage_audit_{v}.json").read_text(encoding="utf-8")
        )
        split_tables: dict[str, list[dict[str, str]]] = {}
        for proto in ("random_stratified", "sequence_similarity", "temporal", "clade_held_out"):
            with (args.splits_dir / f"splits_{proto}_{v}.csv").open(
                "r", encoding="utf-8", newline=""
            ) as f:
                split_tables[proto] = list(csv.DictReader(f))

        summary = aggregate_gate3_summary(
            exposure_rows,
            sim_summary,
            split_manifest,
            leakage_audit,
            split_tables,
            config,
        )

        # Record SHA-256 digests of all locked Phase 3 artifacts
        phase3_artifacts = [
            args.config,
            args.splits_dir / f"pairwise_identity_{v}.csv",
            args.splits_dir / f"similarity_clusters_{v}.csv",
            args.splits_dir / f"similarity_summary_{v}.json",
            args.splits_dir / f"splits_random_stratified_{v}.csv",
            args.splits_dir / f"splits_sequence_similarity_{v}.csv",
            args.splits_dir / f"splits_temporal_{v}.csv",
            args.splits_dir / f"splits_clade_held_out_{v}.csv",
            args.splits_dir / f"split_index_manifest_{v}.json",
            args.splits_dir / f"split_leakage_audit_{v}.json",
            args.exposure_out,
        ]
        summary["phase3_artifact_sha256"] = {
            p.as_posix(): compute_sha256(p) for p in phase3_artifacts if p.exists()
        }

        args.summary_out.parent.mkdir(parents=True, exist_ok=True)
        args.summary_out.write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )

        all87 = summary["checkpoint3_3_reference_db_exposure_proxy"]["all_87_rbds"]
        logger.info(
            "Checkpoint 3.3 exposure proxy audit complete (%s): %d/%d resolved public dates | "
            "UniProtKB=%d | UniParc-only=%d | UniRef50=%d | wetlab>=2021 & seq<=ESM2=%d",
            v,
            all87["n_resolved_public_date"],
            all87["n_sequences"],
            all87["n_uniprotkb_matched"],
            all87["n_uniparc_only_matched"],
            all87["n_uniref50_matched"],
            all87["n_wetlab_post_2020_but_seq_pre_esm2"],
        )
        for mkey, stats in all87["by_plm_cutoff"].items():
            logger.info(
                "  %-8s (<=%s): exact_pre=%2d/%d (%.1f%%) | tiers=%s",
                stats["model_label"],
                stats["cutoff_date"],
                stats["n_exact_pre_cutoff_public"],
                all87["n_sequences"],
                stats["frac_exact_pre_cutoff_public"] * 100.0,
                stats["tier_counts"],
            )
        return 0
    finally:
        _close_file_handlers(logger)


if __name__ == "__main__":
    raise SystemExit(main())
