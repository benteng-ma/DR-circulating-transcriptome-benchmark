# Literature search strategy

Cutoff date: **2026-08-27**.

Databases: PubMed, PubMed Central, Europe PMC, Crossref, journal official pages,
and article supplements. Google Scholar scraping is excluded. Search strings are
defined in `scripts/query_pubmed.R`. Search exports are raw discovery records;
inclusion and signature extraction require manual source verification.

## Execution log

- Executed: 2026-08-27 through NCBI E-utilities JSON endpoints.
- Query rows: 262; unique PMIDs from the seven locked queries: 232.
- GEO citation seeds: PMID 37334311, 39466432, 35989592, and 34006945.
- Unique PubMed candidate metadata records after seeding: 235.
- The first optional `rentrez`-based execution was not completed because its
  Windows `curl` dependency failed to install under R 4.6.1. The successful
  direct E-utilities execution used identical queries and cutoff.
- All records remain candidates until full text and supplements are checked.
