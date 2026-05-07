import streamlit as st

st.set_page_config(page_title="LNA Design Workflow", layout="wide")
st.title("📖 LNA 設計與篩選流程說明")

st.markdown("以下為本系統所使用的設計概念與篩選標準：")

try:
    with open("LNA_GapmeR_circRNA_designer_workflow.md", "r", encoding="utf-8") as f:
        st.markdown(f.read())
except FileNotFoundError:
    st.error("找不到 LNA_GapmeR_circRNA_designer_workflow.md 檔案。請確保檔案與主程式位於同一資料夾。")
