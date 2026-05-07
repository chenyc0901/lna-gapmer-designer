# LNA GapmeR circRNA Designer

Automated tool for designing LNA GapmeR antisense oligonucleotides targeting circular RNA back-splice junctions (BSJs).

## Features

- Sliding-window candidate generation across the BSJ (16/18/20-mer)
- LNA architecture assignment (3-10-3, 3-12-3, 4-10-4, 4-12-4)
- GC content & homopolymer filtering
- Online NCBI BLASTn off-target screening (human `refseq_rna`)
- Automatic mismatch control design
- Excel export with Top Candidates / Controls / Rejected sheets

## Run locally

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
streamlit run lna_designer_app.py
```

## Input format

Provide the back-splice junction with `|` marking the donor/acceptor boundary:

```
AAAGTCAAGTCTGAAAAG|CAATGTTGTCCACTGGGC
```

## Files

- `lna_designer_app.py` — Streamlit UI
- `lna_core.py` — Pipeline logic
- `pages/workflow.py` — In-app workflow documentation
- `LNA_GapmeR_circRNA_designer_workflow.md` — Design rationale
