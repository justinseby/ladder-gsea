<<<<<<< HEAD
# ladder-gsea
=======
# LADDER · `ladder-gsea`

**Literature-Assisted Dual-annotation and Evidence-based Reasoning**

A Python package for LLM-powered gene set dual annotation and literature validation, designed for computational biology workflows in cancer genomics and multi-omics research.

---

## Overview

LADDER annotates gene sets by running a **dual- LLM annotation** — one is using pathway enrichment results (GO, Reactome, KEGG via Enrichr), one using only the model's prior knowledge — then retrieves relevant PubMed literature and runs a second LLM call to **validate and adjudicate** between the two annotations. The result is a single confidence-scored, literature-supported pathway annotation per gene set.

The pipeline has three stages:

```
Gene set → [1] Dual Annotation (Direct LLM annotation + Enrichment Driven LLM Annotation)
         → [2] PubMed Retrieval (LADDER journal list only; abstracts, optional PMC full text)
         → [3] LLM as a judge Validation using the retrieved literature
         → Final LADDER Result
```

---

## Installation

```bash
pip install ladder-gsea
```

---

## Quick Start

```python
from ladder import LADDERAnnotator, LADDERConfig

config = LADDERConfig(
    llm_provider   = "openai",          # "openai" | "deepseek" | "anthropic"
    llm_api_key    = "sk-...",
    pubmed_context = "Acute Myeloid Leukemia, AML",
    ncbi_email     = "you@gmail.com",
)

annotator = LADDERAnnotator(config)

result = annotator.run(genes=["TP53", "FLT3", "DNMT3A", "MDM2", "PIM1"])

print(result.final_process)   # e.g. "Transcriptional Regulation and Apoptosis in AML"
print(result.final_conf)      # e.g. 0.87
print(result.conflict)        # True/False — conflicting evidence in the literature
```

---

## Batch Annotation

Annotate multiple gene sets (e.g. network communities) in one call:

```python
results = annotator.run_batch({
    "community_1": ["TP53", "MDM2", "CDKN1A", "BAX"],
    "community_2": ["FLT3", "KIT", "PDGFRA", "PDGFD"],
    "community_3": ["HOXA9", "HOXA5", "PBX3", "MEIS1"],
})

for r in results:
    print(f"{r.gene_set_id}: {r.final_process} (conf={r.final_conf:.2f})")
```

---

## Configuration

All options are set in `LADDERConfig`:

```python
config = LADDERConfig(
    # Required
    llm_provider   = "openai",                    # LLM backend
    llm_api_key    = "sk-...",                    # API key for chosen provider
    pubmed_context = "Acute Myeloid Leukemia, AML, leukemia",  # Disease/context terms
    ncbi_email     = "you@institution.edu",       # Required by NCBI E-utilities policy

    # Optional
    llm_model      = "deepseek-chat",                   # Defaults: gpt-4o / deepseek-chat / claude-sonnet-4-20250514
    ncbi_api_key   = "...",                       # Free NCBI key — raises rate limit from 3 to 10 req/s
    max_papers     = 50,                          # Max PubMed papers per gene set
    use_full_text  = False,                       # True: also use PMC full text for gene matching (slower)
    max_tokens_ann = 4000,                        # Token budget for annotation call
    max_tokens_val = 8000,                        # Token budget for validation call
    system_prompt  = "You are a bioinformatics expert focused on AML...",  # Override default
)
```

**Getting an NCBI API key** (free, recommended): [https://www.ncbi.nlm.nih.gov/account/](https://www.ncbi.nlm.nih.gov/account/)

---

## Result Fields

`LADDERResult` contains the full output of all three pipeline stages:

### Annotation

| Field                                                    | Description                                             |
| -------------------------------------------------------- | ------------------------------------------------------- |
| `genes`                                                  | Input gene list                                         |
| `enrichment_pathways`                                    | Enrichr pathways used (empty if gseapy not installed)   |
| `proc_with` / `conf_with`                                | Annotation from the enrichment-driven annotation module |
| `proc_without` / `conf_without`                          | Annotation from the direct-LLM annotation module        |
| `analysis_with` / `analysis_without`                     | Detailed LLM analysis text for each annotation module   |
| `reasoning_with` / `reasoning_without`                   | Pathway reasoning for each annotation module            |
| `contributing_genes_with` / `contributing_genes_without` | Key genes associated with each annotation module        |

### Validation

| Field                                    | Description                                              |
| ---------------------------------------- | -------------------------------------------------------- |
| `final_process`                          | Final Literature-validated winning process name          |
| `final_conf`                             | Final confidence score (0–1)                             |
| `conf_with_after` / `conf_without_after` | Updated confidence scores after validation module        |
| `conflict`                               | `True` if contradictory evidence was found across papers |
| `conflict_desc`                          | Description of the conflict (or "No conflicts detected") |
| `validation_text`                        | Full LLM validation summary                              |
| `papers_used`                            | Papers sent to the LLM: `Paper n (Author et al.) \| title \| journal (year) \| PMID` |

### PubMed

| Field             | Description                                  |
| ----------------- | -------------------------------------------- |
| `papers`          | List of paper dicts sent to the LLM          |
| `papers_total`    | Number of papers sent to the LLM             |
| `papers_fulltext` | Papers with PMC full text (only if `use_full_text=True`) |

Each paper dict includes: `title`, `authors`, `first_author`, `journal`, `year`, `pmid`, `pmcid`, `abstract`, `full_text`, `genes_mentioned`, `gene_count`, `in_journal_list`.

### Unknown processes

If an annotation arm returns "Unknown Pathway", that arm is labelled `unknown process` with confidence 0 and is not validated. If both arms are unknown, PubMed retrieval and validation are skipped and `final_process` is `unknown process` with confidence 0.

---

## Journal List

LADDER ships with a manually curated journal list, bundled at `ladder/data/LADDER_journal_list.csv` and loaded automatically — no setup needed. Papers are matched to the list by journal name first, then by print ISSN or electronic ISSN. Only papers from listed journals whose abstract mentions at least one query gene are sent to the validation step — up to `max_papers` (default 50), most query genes mentioned first. If no paper qualifies, the annotation with the higher confidence is kept.

By default genes are matched in the abstract only (same as the LADDER website). Set `use_full_text=True` to also download PubMed Central full text for open-access papers and use it for gene matching; this is slower, and the validation prompt still receives the abstract.

---

## Requirements

- Python ≥ 3.9
- `requests >= 2.28`
- `pandas >= 1.5`
- `gseapy >= 1.0`
- An API key for at least one supported LLM provider
- An NCBI account email (required by NCBI E-utilities policy)

---

## Citation

If you use LADDER in your research, please cite:

> _LADDER: Literature-Assisted Dual-annotation and Evidence-based Reasoning for gene set annotation_ (manuscript in preparation)

---

## License

MIT
>>>>>>> da34f71 (Initial commit)
