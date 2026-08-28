#!/usr/bin/env python3
"""Retrieve and triage open full texts for candidate DR signatures.

This script is intentionally conservative: keyword and accession hits create a
manual-review queue only. They never establish signature eligibility or data
lineage automatically.
"""

from __future__ import annotations

import csv
import hashlib
import html
import re
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
LITERATURE = ROOT / "literature"
RAW_XML = LITERATURE / "fulltext_xml"
ACCESS_DATE = "2026-08-27"
QUERY_IDS = {"Q00_GEO_CITATION", "Q01", "Q02", "Q03", "Q04", "Q05", "Q06", "Q07"}
ACCESSIONS = ("GSE221521", "GSE189005", "GSE185011", "GSE160306")
KEYWORDS = {
    "signature": r"\bsignature(?:s)?\b",
    "classifier": r"\bclassif(?:ier|ication|ying)\b",
    "roc_auc": r"\b(?:ROC|AUC|area under the curve)\b",
    "hub_gene": r"\bhub gene(?:s)?\b",
    "external_validation": r"\bexternal(?:ly)? validat(?:e|ed|ion)\b",
    "lasso": r"\bLASSO\b",
    "logistic": r"\blogistic regression\b",
    "random_forest": r"\brandom forest\b",
    "svm": r"\b(?:support vector machine|SVM)\b",
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def normalized_text(root: ET.Element) -> str:
    text = " ".join(root.itertext())
    text = html.unescape(text)
    return re.sub(r"\s+", " ", text).strip()


def context_windows(text: str, pattern: str, radius: int = 260) -> list[str]:
    windows: list[str] = []
    for match in re.finditer(pattern, text, flags=re.IGNORECASE):
        start = max(0, match.start() - radius)
        end = min(len(text), match.end() + radius)
        windows.append(text[start:end])
    return windows


def main() -> None:
    RAW_XML.mkdir(parents=True, exist_ok=True)
    queries = read_csv(LITERATURE / "pubmed_query_results.csv")
    metadata = read_csv(LITERATURE / "pubmed_candidate_metadata.csv")

    query_map: dict[str, set[str]] = defaultdict(set)
    for row in queries:
        if row["query_id"] in QUERY_IDS:
            query_map[row["pmid"]].add(row["query_id"])

    candidates = [
        row for row in metadata
        if row["pmid"] in query_map and row.get("pmcid", "").upper().startswith("PMC")
    ]
    candidates.sort(key=lambda row: int(row["pmid"]))

    manifest: list[dict[str, object]] = []
    triage: list[dict[str, object]] = []
    accession_hits: list[dict[str, object]] = []

    for index, row in enumerate(candidates):
        pmcid = row["pmcid"].upper()
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
        target = RAW_XML / f"{pmcid}.xml"
        status = "cached"
        error = ""

        if not target.exists() or target.stat().st_size == 0:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "DR-circulating-transcriptome-benchmark/0.1 (literature audit)"},
            )
            try:
                with urllib.request.urlopen(request, timeout=45) as response:
                    payload = response.read()
                target.write_bytes(payload)
                status = "downloaded"
                time.sleep(0.25)
            except (urllib.error.URLError, TimeoutError) as exc:
                status = "failed"
                error = str(exc)

        payload = target.read_bytes() if target.exists() else b""
        digest = hashlib.sha256(payload).hexdigest() if payload else ""
        manifest.append({
            "pmid": row["pmid"],
            "pmcid": pmcid,
            "title": row["title"],
            "pubdate": row["pubdate"],
            "journal": row["journal"],
            "doi": row["doi"],
            "query_ids": ";".join(sorted(query_map[row["pmid"]])),
            "source_url": url,
            "retrieval_status": status,
            "bytes": len(payload),
            "sha256": digest,
            "accessed_on": ACCESS_DATE,
            "error": error,
        })

        if not payload:
            continue
        try:
            root = ET.fromstring(payload)
        except ET.ParseError as exc:
            manifest[-1]["retrieval_status"] = "parse_failed"
            manifest[-1]["error"] = str(exc)
            continue

        text = normalized_text(root)
        counts: dict[str, int] = {}
        for accession in ACCESSIONS:
            windows = context_windows(text, re.escape(accession))
            counts[accession] = len(windows)
            for hit_number, window in enumerate(windows, start=1):
                accession_hits.append({
                    "pmid": row["pmid"],
                    "pmcid": pmcid,
                    "title": row["title"],
                    "accession": accession,
                    "hit_number": hit_number,
                    "context": window,
                    "verification_status": "manual_review_required",
                })

        keyword_counts = {
            name: len(re.findall(pattern, text, flags=re.IGNORECASE))
            for name, pattern in KEYWORDS.items()
        }
        triage.append({
            "pmid": row["pmid"],
            "pmcid": pmcid,
            "title": row["title"],
            "pubdate": row["pubdate"],
            "journal": row["journal"],
            "doi": row["doi"],
            "query_ids": ";".join(sorted(query_map[row["pmid"]])),
            **{f"n_{accession}": counts[accession] for accession in ACCESSIONS},
            **{f"n_{name}": count for name, count in keyword_counts.items()},
            "automated_disposition": (
                "priority_manual_review"
                if sum(counts.values()) > 0 and (
                    keyword_counts["signature"] + keyword_counts["classifier"]
                    + keyword_counts["roc_auc"] + keyword_counts["external_validation"]
                ) > 0
                else "context_or_exclusion_review"
            ),
            "eligibility_status": "not_determined_by_automation",
        })

        if index and index % 20 == 0:
            print(f"Processed {index + 1}/{len(candidates)} full texts")

    write_csv(
        LITERATURE / "fulltext_manifest.csv",
        manifest,
        [
            "pmid", "pmcid", "title", "pubdate", "journal", "doi", "query_ids",
            "source_url", "retrieval_status", "bytes", "sha256", "accessed_on", "error",
        ],
    )
    write_csv(
        LITERATURE / "fulltext_triage.csv",
        triage,
        [
            "pmid", "pmcid", "title", "pubdate", "journal", "doi", "query_ids",
            *(f"n_{accession}" for accession in ACCESSIONS),
            *(f"n_{name}" for name in KEYWORDS),
            "automated_disposition", "eligibility_status",
        ],
    )
    write_csv(
        LITERATURE / "fulltext_accession_hits.csv",
        accession_hits,
        [
            "pmid", "pmcid", "title", "accession", "hit_number", "context",
            "verification_status",
        ],
    )
    print(
        f"Wrote {len(manifest)} manifest rows, {len(triage)} triage rows, "
        f"and {len(accession_hits)} accession hits."
    )


if __name__ == "__main__":
    main()
