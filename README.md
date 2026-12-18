# 天擇實驗室 V2.2.1

演化／天擇的代理式模擬網頁（自主學習作品）。網頁：https://kenlin08.github.io/natural-selection-lab/

## 版本
- **V2.2.1**（2026-12-18）：依「V2.2 驗證後修改決議」，只改文字、標示與說明，模型和 V2.2 相同（模擬結果逐位元相同）。
  - 「人為天擇」改名：設定區塊「指定存活率選汰（依體色）」，其他位置「指定選汰」，並說明不是人工育種。
  - 死因、找不到配偶、跨區交配指數、天敵新生與死亡標示為「上一代」（原始數據不移動）；網頁 CSV 欄位改中文名稱並附欄位說明。
  - 補充模型限制（子代與天敵上限、抗病力的代價、突變率的教學性質、環境負載力的定義、速度上限 2.5、隨機種子與重複實驗）。
  - 修改內容與回歸測試：`docs/v2.2.1-changes.md`。
- **V2.2**：演化模型準確性修正與驗證（`docs/v2.2-report.md`）；數據驗證（`analysis/v2.2-validation/REPORT.md`）。

## 檔案
- `index.html`：完整成品（單一檔案，含畫面、模擬核心與背景運算用的「天擇比較實驗」）
- `src/sim.js`：模擬核心（蟲、天敵、遺傳、環境、指標），網頁、背景運算與 Node.js 共用同一份
- `src/evo.src.html`：畫面模板；`src/build.js` 把 sim.js 嵌進模板產生 index.html
- `src/lib.js`：在 Node.js 不開網頁直接跑模擬
- `src/unit.js`：單元測試（天擇函數、突變率／幅度、配偶距離、疾病密度、跨區交配指數 NA、雙峰判斷、種子重現）
- `src/settest.js`：檢查每一個設定都會改變模擬結果
- `src/exp.js`：四種天擇 × 10 個種子 × 100 代比較實驗（與網頁「天擇比較實驗」相同設定）
- `tests/same_results.js`：比較兩份 sim.js 的模擬結果是否完全相同（只改文字的版本用）
- `tests/browser.js`：瀏覽器測試（需要 playwright）
- `analysis/v2.2-validation/`：族群下降、天敵、地理隔離的數據驗證（計畫、程式、每代原始數據、報告）
- `data/README.md`：data 資料夾各檔案與欄位的說明
- `src/exp2.js`：預設設定長期穩定性、左右兩種背景有無屏障的比較
- `src/inv.js`、`src/inv2.js`：穩定性天擇標準差為何沒有下降的調查（`sim_v21.js` 是舊版 V2.1 核心，用來對照）
- `data/`：上述實驗的輸出（`compare_results.csv` 是每個種子每一代的完整數據）

## 自己重跑
```
node src/build.js      # 產生 src/evo.html（再複製成 index.html）
node src/unit.js       # 單元測試
node src/settest.js    # 每個設定都有作用
node src/exp.js        # 四種天擇比較（約 1 分鐘）
```
