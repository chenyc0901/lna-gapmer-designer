# LNA GapmeR Designer Walkthrough

I have successfully built and configured the **Automated LNA GapmeR Designer** according to your requirements.

## What was built

1. **Core Backend (`lna_core.py`)**
   - Implements the complete design algorithm outlined in your workflow document.
   - Extracts sliding windows across the back-splice junction (BSJ) based on specified lengths (16, 18, 20-mer).
   - Translates target sequences to antisense order sequences.
   - Filters candidate oligos based on GC content and homopolymer frequency.
   - Leverages `Bio.Blast.NCBIWWW` to connect to the online NCBI BLASTn API, querying the human transcriptome (`refseq_rna`) for off-target validation of the top 5 candidates.
   - Dynamically constructs LNA architecture notations and creates customized Scramble/Mismatch controls based on your best candidate.

2. **Streamlit Frontend (`lna_designer_app.py`)**
   - Provides a clean, modern, browser-based UI.
   - **Input:** A simple text box to accept the `donor|acceptor` sequences.
   - **Configuration:** Sliders and toggles on the sidebar to adjust GC filters and toggle the online BLAST check.
   - **Output Display:** Presents the output results as interactive HTML tables inside the window (`st.dataframe`).
   - **Download Function:** Provides clear, clickable buttons to instantly download "Top Candidates", "Controls", and "Rejected Candidates" as CSV files.

## How to Run the Tool

Since the logic and dependencies are set up in your virtual environment, simply activate it and start the web server from your terminal:

```bash
cd "/Users/ycc_claw/Desktop/LNA design"
source venv/bin/activate
streamlit run lna_designer_app.py
```

This will automatically open the Streamlit application in your default web browser where you can input sequences and click the **Run LNA Design Workflow** button.

> [!TIP]
> The online BLASTn search may take 1-2 minutes depending on NCBI's server load. The Streamlit app will display a spinner while it runs in the background. If you just want to test the filtering and sequence generation quickly, you can uncheck the **"Run Online BLASTn for Off-targets"** toggle in the sidebar.
