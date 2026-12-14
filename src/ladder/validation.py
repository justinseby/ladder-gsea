"""
validation.py — literature validation of annotation results.

Single public entry point:

    result = validate(annotation=ann_result, papers=papers, config=config)

Takes the AnnotationResult from annotation.py and the paper list from
pubmed.py, runs a second LLM call that reads the abstracts and updates
both confidence scores, selects the better-supported process, and flags
any conflicting evidence across the retrieved papers.

Returns a ValidationResult dataclass.
If no papers are provided, returns a ValidationResult with scores
carried over from the annotation unchanged and a note explaining why.
A process annotated as unknown keeps confidence 0 and is not validated.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Dict, List

from ladder._llm import call_llm

if TYPE_CHECKING:
    from ladder.config import LADDERConfig
    from ladder.annotation import AnnotationResult


# ── Return type ───────────────────────────────────────────────────────────────

@dataclass
class ValidationResult:
    """
    Structured output from one validation call.

    Fields
    ------
    conf_with_before      : Confidence of with-enrichment arm before validation
    conf_with_after       : Confidence of with-enrichment arm after validation
    conf_without_before   : Confidence of without-enrichment arm before validation
    conf_without_after    : Confidence of without-enrichment arm after validation

    final_process         : Literature-validated winning process name
    final_conf            : Confidence of the validated winner

    conflict              : True if papers contain contradictory evidence
    conflict_desc         : Human-readable description of the conflict (or "No conflicts detected")

    validation_text       : Full validation summary from the LLM
    papers_used           : Papers sent to the LLM, built in code as
                            "Paper n (FirstAuthor et al.) | title | journal (year) | PMID: x"

    raw_response          : Full LLM response string (for debugging)
    """

    conf_with_before:    float
    conf_with_after:     float
    conf_without_before: float
    conf_without_after:  float

    final_process:       str
    final_conf:          float

    conflict:            bool
    conflict_desc:       str

    validation_text:     str
    papers_used:         List[str]

    raw_response:        str


# ── Public entry point ────────────────────────────────────────────────────────

def validate(
    annotation:  "AnnotationResult",
    papers:      List[Dict],
    config,
    gene_set_id: str = "1",
) -> ValidationResult:
    """
    Validate an AnnotationResult against a list of PubMed papers.

    Steps:
        1. If no papers, return ValidationResult carrying annotation
           scores forward unchanged
        2. Build validation prompt from annotation fields + paper abstracts
        3. Call LLM once via call_llm()
        4. Parse structured fields from the response
        5. Return ValidationResult
    """
    # Step 1 — no papers: pass-through with explanation
    if not papers:
        final = (
            annotation.proc_with
            if annotation.conf_with >= annotation.conf_without
            else annotation.proc_without
        )
        return ValidationResult(
            conf_with_before    = annotation.conf_with,
            conf_with_after     = annotation.conf_with,
            conf_without_before = annotation.conf_without,
            conf_without_after  = annotation.conf_without,
            final_process       = final,
            final_conf          = max(annotation.conf_with, annotation.conf_without),
            conflict            = False,
            conflict_desc       = "No papers available.",
            validation_text     = "No PubMed papers from the LADDER journal list "
                                  "found for these genes.",
            papers_used         = [],
            raw_response        = "",
        )

    # Step 2 — build prompt
    prompt = _build_prompt(annotation, papers, gene_set_id)

    # Step 3 — LLM call
    raw = call_llm(
        config,
        system_prompt=config.system_prompt,
        user_prompt=prompt,
        max_tokens=config.max_tokens_val,
    )

    # Step 4 — parse
    parsed = _parse_response(raw, annotation)

    # Unknown processes are never validated — their confidence stays 0
    conf_with_after    = 0.0 if is_unknown(annotation.proc_with)    else parsed["conf_with_after"]
    conf_without_after = 0.0 if is_unknown(annotation.proc_without) else parsed["conf_without_after"]

    # Step 5 — return
    return ValidationResult(
        conf_with_before    = annotation.conf_with,
        conf_with_after     = conf_with_after,
        conf_without_before = annotation.conf_without,
        conf_without_after  = conf_without_after,
        final_process       = parsed["final_process"],
        final_conf          = parsed["final_conf"],
        conflict            = parsed["conflict"],
        conflict_desc       = parsed["conflict_desc"],
        validation_text     = parsed["validation_text"],
        papers_used         = papers_used_list(papers),
        raw_response        = raw,
    )


# ── Unknown process + papers used helpers ─────────────────────────────────────

UNKNOWN_PROCESS_LABEL = "unknown process"


def is_unknown(process_name: str) -> bool:
    """True for 'unknown process', the annotation prompt's 'Unknown Pathway',
    and the parser fallback 'Unknown Process WITH/WITHOUT Enrichment'."""
    n = str(process_name or "").strip().lower()
    return (
        n == UNKNOWN_PROCESS_LABEL
        or n.startswith("unknown pathway")
        or n.startswith("unknown process")
    )


def papers_used_list(papers: List[Dict]) -> List[str]:
    """Code-built list of the papers sent to the LLM (same numbering as the prompt)."""
    return [
        "Paper {n} ({fa} et al.) | {title} | {journal} ({year}) | PMID: {pmid}".format(
            n=i,
            fa=p.get("first_author", "Unknown"),
            title=str(p.get("title", "")).replace("|", "/"),
            journal=p.get("journal", "Unknown"),
            year=p.get("year", "Unknown"),
            pmid=p.get("pmid") or "N/A",
        )
        for i, p in enumerate(papers, 1)
    ]


# ── Prompt builder ────────────────────────────────────────────────────────────

def _build_prompt(
    annotation:  "AnnotationResult",
    papers:      List[Dict],
    gene_set_id: str = "1",
) -> str:
    """Build the validation prompt from annotation fields and paper abstracts."""

    genes_str = ", ".join(annotation.genes)

    papers_section = ""
    for i, p in enumerate(papers, 1):
        papers_section += (
            f"PAPER {i} ({p.get('first_author', 'Unknown')} et al.):\n"
            f"Title: {p['title']}\n"
            f"Authors: {p['authors']}\n"
            f"Journal: {p['journal']} ({p['year']})\n"
            f"Genes Mentioned: {', '.join(p['genes_mentioned'])}\n"
            f"Abstract: {p['abstract']}\n\n"
        )

    conf_with    = annotation.conf_with
    conf_without = annotation.conf_without

    return f"""You are a scientific expert in genomics and bioinformatics tasked with validating gene set analysis results using ONLY the provided literature.

GENE SET ID: {gene_set_id}
GENES: {genes_str}

ORIGINAL ANALYSIS WITH ENRICHMENT:
Process Name: {annotation.proc_with}
Original Confidence Score: {conf_with}
Analysis: {annotation.analysis_with[:1000]}...

ORIGINAL ANALYSIS WITHOUT ENRICHMENT:
Process Name: {annotation.proc_without}
Original Confidence Score: {conf_without}
Analysis: {annotation.analysis_without[:1000]}...

PROVIDED LITERATURE (USE ONLY THESE STUDIES):
{papers_section}

VALIDATION TASK:
Based STRICTLY on the provided literature above, evaluate both analyses and provide updated confidence scores.

**ABSOLUTE REQUIREMENT FOR PAPER CITATIONS:**
Whenever you reference a paper anywhere in your response, always use the exact label given in that paper's PAPER header:
"Paper X (FirstAuthorLastName et al.)"
For example: "Paper 3 (Nakamura et al.) shows..." or "supported by Paper 1 (Chen et al.) and Paper 4 (Okafor et al.)"
Copy the surname EXACTLY as it appears in the PAPER header - do NOT re-derive it from the Authors line.
Do NOT use bare numbers like "Paper 3" alone, and do NOT spell out full titles or complete author lists in-line - the first-author-et-al form is sufficient everywhere in the response.

CRITICAL REQUIREMENTS:
1. Use ONLY the provided papers - do not add external knowledge
2. For each process, check if the genes are supported by the literature
3. Provide updated confidence scores based on evidence strength
4. Select the better-supported process as the final choice
5. **MANDATORY: When referencing papers by number anywhere in your analysis text, always use the "Paper X (FirstAuthor et al.)" label from the PAPER header - never bare numbers, never full citations.**
6. The final selected process MUST be either:
   (a) exactly one of the two original process names, OR
   (b) "Neither process" ONLY if both updated confidence scores (Updated Confidence With Enrichment, Updated Confidence Without Enrichment) are <= 0.05.

7. The final confidence MUST follow:
   - If a process is selected: Final Confidence = the updated confidence of that selected process.
   - If "Neither process" is selected: Final Confidence = max(Updated Confidence With Enrichment, Updated Confidence Without Enrichment).

FORMAT YOUR RESPONSE EXACTLY AS FOLLOWS (plain text, no markdown bold):

VALIDATION OF ENRICHMENT ANALYSIS:
Evidence Assessment: [Detailed assessment based strictly on provided papers]
Original Confidence: {conf_with}
Updated Confidence: [Your revised score 0.00-1.00 based on literature evidence]
Supporting Papers: [List paper numbers that support this process]

VALIDATION OF DIRECT ANALYSIS:
Evidence Assessment: [Detailed assessment based strictly on provided papers]
Original Confidence: {conf_without}
Updated Confidence: [Your revised score 0.00-1.00 based on literature evidence]
Supporting Papers: [List paper numbers that support this process]

FINAL PROCESS SELECTION:
Selected Process: [Choose the better-supported process name]
Final Confidence: [The updated confidence score for your selected process]
Selection Reasoning: [Explain why this process has stronger literature support]

CONFLICT ANALYSIS:
Review all papers for contradictory evidence about gene functions, pathway assignments, or experimental results.
CONFLICTING_EVIDENCE_FOUND: [TRUE/FALSE]
CONFLICT_DESCRIPTION: [Brief description of any conflicts found, or "No conflicts detected"]

VALIDATION ANALYSIS TEXT:
[Comprehensive summary of all changes made, reasoning for confidence adjustments, and evidence from the provided studies that led to the final process selection.
Use "Paper X (FirstAuthor et al.)" format for any paper references.]"""


# ── Response parser ───────────────────────────────────────────────────────────

def _parse_response(raw: str, annotation: "AnnotationResult") -> Dict:
    """
    Parse all structured fields from the validation LLM response.
    Labels tolerate markdown bold (e.g. "Updated Confidence: **0.85**").
    Every field falls back gracefully if the pattern is not matched —
    annotation scores are used as fallbacks so nothing is ever None.
    """
    out: Dict = {}

    # Updated confidence — with-enrichment arm
    m = re.search(
        r"VALIDATION OF ENRICHMENT ANALYSIS:.*?Updated Confidence:[\s*]*([\d.]+)",
        raw, re.DOTALL,
    )
    out["conf_with_after"] = float(m.group(1)) if m else annotation.conf_with

    # Updated confidence — without-enrichment arm
    m = re.search(
        r"VALIDATION OF DIRECT ANALYSIS:.*?Updated Confidence:[\s*]*([\d.]+)",
        raw, re.DOTALL,
    )
    out["conf_without_after"] = float(m.group(1)) if m else annotation.conf_without

    # Final selected process (strip markdown bold)
    m = re.search(r"Selected Process:[\s*]*(.+?)(?=\n|$)", raw)
    out["final_process"] = (
        m.group(1).strip().strip("*").strip() if m else annotation.proc_with
    )

    # Final confidence
    m = re.search(r"Final Confidence:[\s*]*([\d.]+)", raw)
    out["final_conf"] = float(m.group(1)) if m else annotation.conf_with

    # Conflict flag
    m = re.search(r"CONFLICTING_EVIDENCE_FOUND:[\s*]*(TRUE|FALSE)", raw, re.IGNORECASE)
    out["conflict"] = (m.group(1).upper() == "TRUE") if m else False

    # Conflict description
    m = re.search(
        r"CONFLICT_DESCRIPTION:[\s*]*(.+?)(?=\n\s*\n|VALIDATION ANALYSIS TEXT:|\Z)",
        raw, re.DOTALL,
    )
    out["conflict_desc"] = m.group(1).strip() if m else "No conflicts detected"

    # Validation summary text
    m = re.search(r"VALIDATION ANALYSIS TEXT:[\s*]*(.+?)\Z", raw, re.DOTALL)
    out["validation_text"] = m.group(1).strip() if m else "No analysis provided"

    return out
