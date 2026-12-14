"""
test.py — install ladder-gsea from TestPyPI into a clean environment and run it.
(Local helper — delete before uploading to PyPI.)

What it does
------------
1. Creates a fresh virtual environment ./testpypi_env (deleted and rebuilt
   each time, so nothing from your local src/ folder can leak in)
2. pip-installs ladder-gsea from TestPyPI (dependencies from real PyPI)
3. Runs the INSTALLED package with every LADDERConfig parameter shown

Usage
-----
    # Install + PubMed retrieval only (no LLM key needed)
    python3 test.py --pubmed-only

    # Install + full pipeline (annotation → PubMed → validation)
    python3 test.py --provider deepseek

    # All parameters
    python3 test.py --provider deepseek --model deepseek-chat \\
        --context "Acute Myeloid Leukemia, AML, leukemia" \\
        --system-prompt "You are a bioinformatics expert. Focus on AML." \\
        --max-papers 50 --max-tokens-ann 4000 --max-tokens-val 8000 \\
        --version 0.0.1

    # Optional: also use PMC full text for gene matching (slower)
    python3 test.py --provider deepseek --full-text

    # Reuse the environment from the last run instead of reinstalling
    python3 test.py --provider deepseek --no-reinstall

Keys are read from the environment, or asked for (hidden):
    DEEPSEEK_API_KEY / OPENAI_API_KEY / ANTHROPIC_API_KEY, NCBI_EMAIL, NCBI_API_KEY
"""

import argparse
import functools
import getpass
import os
import shutil
import subprocess
import sys

import time
from pathlib import Path

print = functools.partial(print, flush=True)  # keep output in order

HERE    = Path(__file__).resolve().parent
ENV_DIR = HERE / "testpypi_env"
ENV_PY  = ENV_DIR / "bin" / "python"

GENE_SETS = {
    "1": ['ADCY2', 'ADGRG1', 'APP', 'BAHCC1', 'CHRNA7', 'COL4A5', 'CYSLTR2', 'ENPP2',
          'GOLGA8A', 'HOXA4', 'HOXA5', 'HOXA9', 'HOXB2', 'HOXB3', 'HOXB5', 'HOXB6',
          'IL1RAP', 'IL2RA', 'KCNK5', 'LAPTM4B', 'LCT', 'LGALS3BP', 'LYRM1', 'MAGED1',
          'MAP1A', 'MMP2', 'MRC1', 'NR6A1', 'PBX3', 'PDE4B', 'PDGFD', 'PIEZO2', 'PIM1',
          'QPRT', 'SELENOP', 'SMC4', 'SNRPN', 'SOCS2', 'TRGC1', 'TRIM16', 'TRPC2'],
}

KEY_ENV = {"deepseek": "DEEPSEEK_API_KEY", "openai": "OPENAI_API_KEY", "anthropic": "ANTHROPIC_API_KEY"}
EXTRAS  = {"deepseek": "", "openai": "[openai]", "anthropic": "[anthropic]"}

DEFAULT_CONTEXT = "Acute Myeloid Leukemia, AML, leukemia"
DEFAULT_SYSTEM_PROMPT = (
    "You are a bioinformatics expert. Focus on Acute Myeloid Leukemia (AML). "
    "Provide detailed pathway analysis with scientific literature support. "
    "Always cite specific papers when discussing pathway relationships."
)


def parse_args():
    ap = argparse.ArgumentParser(description="Install ladder-gsea from TestPyPI and run it")
    ap.add_argument("--version", default="0.0.1", help="ladder-gsea version to install from TestPyPI")
    ap.add_argument("--no-reinstall", action="store_true", help="reuse ./testpypi_env from the last run")
    ap.add_argument("--pubmed-only", action="store_true", help="skip the LLM; run PubMed retrieval only")
    # LADDERConfig parameters
    ap.add_argument("--provider", choices=list(KEY_ENV), default="deepseek")
    ap.add_argument("--model", default=None, help="default: gpt-4o / deepseek-chat / claude-sonnet-4-20250514")
    ap.add_argument("--context", default=DEFAULT_CONTEXT, help="pubmed_context (comma-separated)")
    ap.add_argument("--system-prompt", default=DEFAULT_SYSTEM_PROMPT)
    ap.add_argument("--max-papers", type=int, default=50)
    ap.add_argument("--max-tokens-ann", type=int, default=4000)
    ap.add_argument("--max-tokens-val", type=int, default=8000)
    ap.add_argument("--full-text", action="store_true", help="use_full_text=True (default False)")
    ap.add_argument("--_inner", action="store_true", help=argparse.SUPPRESS)
    return ap.parse_args()


def ask(env_name, prompt, secret=False, required=True):
    val = os.environ.get(env_name, "").strip()
    if val or (env_name in os.environ and not required):
        return val
    try:
        val = (getpass.getpass(prompt) if secret else input(prompt)).strip()
    except EOFError:
        val = ""
    if required and not val:
        sys.exit(f"{env_name} is required.")
    return val


# ── Step 1–2: build a clean env and install from TestPyPI ─────────────────────

def install(args):
    if args.no_reinstall and ENV_PY.exists():
        print(f"Reusing {ENV_DIR}\n")
        return
    if ENV_DIR.exists():
        shutil.rmtree(ENV_DIR)
    print(f"[1/3] Creating clean environment: {ENV_DIR}")
    subprocess.run([sys.executable, "-m", "venv", str(ENV_DIR)], check=True)
    subprocess.run([str(ENV_PY), "-m", "pip", "install", "-q", "--upgrade", "pip"], check=True)

    spec = f"ladder-gsea{EXTRAS[args.provider]}=={args.version}"
    print(f"[2/3] pip install {spec}  (from TestPyPI, dependencies from PyPI)")
    t0 = time.time()
    subprocess.run([
        str(ENV_PY), "-m", "pip", "install", "-q", "--no-cache-dir",
        "--index-url", "https://test.pypi.org/simple/",
        "--extra-index-url", "https://pypi.org/simple/",
        spec,
    ], check=True)
    print(f"      installed in {time.time() - t0:.0f}s\n")


# ── Step 3: run the installed package (executed inside testpypi_env) ──────────

def run_inner(args):
    import importlib.metadata as md
    import ladder
    from ladder import LADDERAnnotator, LADDERConfig
    from ladder import pubmed
    from ladder.validation import papers_used_list

    location = Path(ladder.__file__).resolve()
    print("[3/3] Running the installed package")
    print(f"      ladder-gsea {md.version('ladder-gsea')} from {location}")
    if str(HERE / "src") in str(location):
        sys.exit("      ✗ Imported from local src/ — not the TestPyPI install. Aborting.")
    print("      ✓ imported from the TestPyPI install (not local src/)")
    print(f"      journal list: {len(pubmed._LIST_JOURNAL_NAMES)} journal names, "
          f"{len(pubmed._LIST_ISSN_SET)} print ISSNs, {len(pubmed._LIST_EISSN_SET)} eISSNs\n")

    email    = ask("NCBI_EMAIL", "NCBI email (required by NCBI): ")
    ncbi_key = ask("NCBI_API_KEY", "NCBI API key (optional, Enter to skip): ", secret=True, required=False)
    api_key  = "not-used" if args.pubmed_only else ask(
        KEY_ENV[args.provider], f"{args.provider} API key (hidden): ", secret=True)

    config = LADDERConfig(
        llm_provider   = args.provider,
        llm_api_key    = api_key,
        pubmed_context = args.context,
        ncbi_email     = email,
        llm_model      = args.model,
        system_prompt  = args.system_prompt,
        ncbi_api_key   = ncbi_key or None,
        max_papers     = args.max_papers,
        max_tokens_ann = args.max_tokens_ann,
        max_tokens_val = args.max_tokens_val,
        use_full_text  = args.full_text,
    )

    print("\nLADDERConfig")
    for k, v in vars(config).items():
        if k in ("llm_api_key", "ncbi_api_key") and v:
            v = "****" + str(v)[-4:]
        print(f"  {k:<15}= {v}")
    print()

    if args.pubmed_only:
        for sid, genes in GENE_SETS.items():
            t0 = time.time()
            papers = pubmed.fetch_papers(genes, config)
            print(f"Gene set {sid} ({len(genes)} genes): {len(papers)} papers in {time.time() - t0:.0f}s · "
                  f"{sum(1 for p in papers if p.get('full_text'))} with PMC full text")
            for line in papers_used_list(papers):
                print("  " + line)
        return

    results = LADDERAnnotator(config).run_batch(GENE_SETS, verbose=True)
    for r in results:
        print("\n" + "═" * 78)
        print(f"Gene set {r.gene_set_id} ({len(r.genes)} genes)")
        print(f"  Enrichment pathways: {len(r.enrichment_pathways)}  {r.enrichment_pathways[:5]}")
        print(f"  With enrichment    : {r.proc_with}  {r.conf_with:.2f} → {r.conf_with_after:.2f}")
        print(f"  Without enrichment : {r.proc_without}  {r.conf_without:.2f} → {r.conf_without_after:.2f}")
        print(f"  FINAL              : {r.final_process}  ({r.final_conf:.2f})")
        print(f"  Conflict           : {r.conflict} — {r.conflict_desc}")
        print(f"  Papers             : {r.papers_total} sent to the LLM · {r.papers_fulltext} with full text")
        print("  Papers used:")
        for line in r.papers_used:
            print("    " + line)
        print(f"  Validation text    : {r.validation_text}")

    try:
        import pandas as pd
        out = Path.cwd() / "testpypi_results.csv"
        pd.DataFrame([{
            "gene_set": r.gene_set_id, "genes": ", ".join(r.genes),
            "proc_with": r.proc_with, "conf_with": r.conf_with, "conf_with_after": r.conf_with_after,
            "proc_without": r.proc_without, "conf_without": r.conf_without,
            "conf_without_after": r.conf_without_after,
            "final_process": r.final_process, "final_conf": r.final_conf,
            "conflict": r.conflict, "conflict_desc": r.conflict_desc,
            "papers_used": " || ".join(r.papers_used), "validation_text": r.validation_text,
        } for r in results]).to_csv(out, index=False)
        print(f"\nSaved → {out}")
    except Exception as e:
        print(f"\n(CSV not saved: {e})")


def main():
    args = parse_args()
    if args._inner:
        run_inner(args)
        return
    install(args)
    # Re-run this script inside the clean env, isolated (-I), so it uses only the
    # TestPyPI install (the package code lives in ./src, which is never on the path).
    cmd = [str(ENV_PY), "-I", str(Path(__file__).resolve()), "--_inner"] + sys.argv[1:]
    sys.exit(subprocess.run(cmd, cwd=str(HERE)).returncode)


if __name__ == "__main__":
    main()
