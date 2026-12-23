# V2.2.2 正式研究報告數據

五項實驗，每組 30 個種子（501–530），每個種子 100 次繁殖（實驗五 120 次）。模型 `src/sim.js` 沒有修改。報告在 `REPORT.md`。

| 資料夾 | 內容 |
|---|---|
| `exp1_三種天擇比較` | 無指定選汰、方向性、穩定性、分裂性 |
| `exp2_天敵與保護色` | 有天敵、無天敵 |
| `exp4_族群大小與遺傳漂變` | 起始 50＋負載力 100、起始 300＋負載力 300 |
| `exp5_地理隔離與族群分化` | 有屏障（遷徙率 0.5%，第 100 代移除）、無屏障 |
| `exp6_突變與遺傳變異` | 突變率 0、突變率 4% |

實驗三（食物競爭與性狀代價）沒有執行：網頁的速度和體型共用同一個設定，無法只讓速度演化，使用者決定先不做。

每個資料夾都有：
- `raw_data.csv`：每個種子、每一代的原始數據
- `summary.csv`：各組統計摘要
- `comparison.csv`：配對差異、信賴區間、檢定、效果量
- `charts/`：圖表
- `experiment_notes.md`：設計、實際參數、結果、異常紀錄
- `color_distribution.csv`：指定世代的體色分布；有些實驗另有補充檔案，說明在該實驗的 `experiment_notes.md`

## 程式

| 檔案 | 用途 |
|---|---|
| `PLAN.md` | 開跑前寫定的分析計畫（commit `e384956`） |
| `harness.js` | 只讀不寫的量測版；直接執行會檢查它和原版 `sim.js` 的結果相同 |
| `run.js` | 執行模擬，輸出到 `raw/` |
| `geneflow.js` | 實驗五的補充量測：跨區基因流；會檢查模擬和 `raw/exp5.json` 相同 |
| `analyze.py` | 統計與圖表（需要 numpy、scipy、pandas、matplotlib、tabulate） |
| `verify_stats.js` | 用另一套統計程式從 `raw_data.csv` 重算 `comparison.csv` 的每一項 |
| `results.json` | 報告引用的數字 |

`raw/`（約 30 MB 的 JSON）沒有放進 GitHub，用下面的指令就能重新產生，結果會完全相同：

```
node harness.js
node run.js exp1 exp2 exp4 exp5 exp6
node geneflow.js 有屏障
node geneflow.js 無屏障
python3 analyze.py
node verify_stats.js
```

## 計畫之後才加入的內容（在檔案裡都標示為「補充」）

- 實驗一：各組和自己起始值的比較、每個種子第 100 代的分布型態。
- 實驗四：改變量的平均方向、和中性理論預測的比較、不配對的檢定。
- 實驗五：跨區基因流，以及第 120 代兩組的差距。計畫要求「遷徙次數」，但無屏障組沒有遷徙機制，兩組無法直接比較，所以加了這個共同指標。
- 實驗六：各組和自己起始值的比較。
