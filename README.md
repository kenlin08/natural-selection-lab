# 天擇實驗室

演化／天擇模擬網頁（自主學習作品）。

- `index.html`：完整成品（單一檔案，含畫面與模擬核心）
- `src/sim.js`：模擬核心（蟲、天敵、遺傳、環境、物種分化指標），不含畫面
- `src/evo.src.html`：畫面模板（按鈕、滑桿、圖表）
- `src/build.js`：把 sim.js 嵌進模板，產生 index.html
- `src/lib.js`：用 Node.js 無畫面跑模擬的小工具
