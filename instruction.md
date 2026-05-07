# 網頁需求說明
幫我建立一個自動化設計LNA的軟體工具

1. 先讀取 [LNA_GapmeR_circRNA_designer](LNA_GapmeR_circRNA_designer_workflow.md)，了解設計的概念

2. 幫我建立一個網頁:
    - 要有讓人輸入 backsplicing junction的序列 (以|標示為backsplicing junction的位置，donor|acceptor)
    - 例如: `AAAGTCAAGTCTGAAAAG|CAAGACTACAAGGACCAC`
    - 建立按鈕，按下後會自動執行 LNA_GapmeR_circRNA_designer所述的流程
    - 用blastn去比對，篩掉non-specific off-target的設計
    - 並且設計一個scramble的control
    - 輸出最好的結果
 

  