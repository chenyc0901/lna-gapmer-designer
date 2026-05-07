import streamlit as st
import pandas as pd
from lna_core import run_pipeline

st.set_page_config(page_title="LNA GapmeR circRNA Designer", layout="wide")

st.title("🧬 Automated LNA GapmeR circRNA Designer")
st.markdown("""
This tool automatically designs LNA GapmeR antisense oligonucleotides targeting circRNA back-splice junctions (BSJs).
It implements sequence generation, architecture assignment, feature filtering, and an online BLASTn off-target check.
""")

st.sidebar.header("Configuration")
st.sidebar.page_link("pages/workflow.py", label="📖 查看 LNA 設計與篩選流程說明")
st.sidebar.markdown("---")
lengths_input = st.sidebar.multiselect("Candidate Lengths", [16, 18, 20], default=[16, 18, 20])
gc_min = st.sidebar.slider("Minimum GC Content (%)", 20, 50, 35)
gc_max = st.sidebar.slider("Maximum GC Content (%)", 50, 80, 65)
do_blast = st.sidebar.checkbox("Run Online BLASTn for Off-targets (Takes longer)", value=True)

st.header("Input Sequence")
bsj_input = st.text_input("Enter Backsplicing Junction Sequence (e.g. donor|acceptor)", 
                          "AAAGTCAAGTCTGAAAAG|CAATGTTGTCCACTGGGC")

import io
def to_excel(df_top, df_ctrl, df_rej):
    output = io.BytesIO()
    with pd.ExcelWriter(output, engine='openpyxl') as writer:
        if not df_top.empty: df_top.to_excel(writer, index=False, sheet_name='Top Candidates')
        if not df_ctrl.empty: df_ctrl.to_excel(writer, index=False, sheet_name='Controls')
        if not df_rej.empty: df_rej.to_excel(writer, index=False, sheet_name='Rejected')
    processed_data = output.getvalue()
    return processed_data

if st.button("Run LNA Design Workflow", type="primary"):
    if "|" not in bsj_input:
        st.error("Input must contain exactly one '|' to mark the backsplicing junction.")
    else:
        success = False
        with st.status("Running LNA Design Pipeline...", expanded=True) as status:
            try:
                df_top, df_rej, df_ctrl = run_pipeline(
                    bsj_str=bsj_input,
                    lengths=lengths_input,
                    gc_min=gc_min,
                    gc_max=gc_max,
                    do_blast=do_blast,
                    progress_callback=lambda msg: st.write(msg)
                )
                status.update(label="Workflow completed successfully!", state="complete", expanded=False)
                success = True
            except Exception as e:
                st.error(f"An error occurred: {e}")
                status.update(label="Workflow failed!", state="error", expanded=True)
                
        if success:
            excel_data = to_excel(df_top, df_ctrl, df_rej)
            st.download_button(
                label="📥 下載完整結果 (Excel 包含所有分頁)",
                data=excel_data,
                file_name="LNA_Design_Results.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                type="primary"
            )
            
            st.subheader("🏆 Top Recommended Candidates")
            if not df_top.empty:
                st.dataframe(df_top, use_container_width=True)
                st.caption("ℹ️ **BLAST Off-target Columns:**  \n"
                           "- **Exact_Offtargets**: 完全匹配到人類轉錄體其他基因的次數（應盡量為 0）  \n"
                           "- **Near_Offtargets**: 只有 1~2 個鹼基不匹配的次數  \n"
                           "- **Offtarget_Penalty**: 根據上述配對次數計算的扣減分數")
            else:
                st.warning("No candidates passed the filters.")
                
            st.subheader("🧪 Recommended Controls")
            if not df_ctrl.empty:
                st.dataframe(df_ctrl, use_container_width=True)
            
            with st.expander("Show Rejected Candidates"):
                if not df_rej.empty:
                    st.dataframe(df_rej, use_container_width=True)
                else:
                    st.info("No candidates were rejected.")
