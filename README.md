# MicroScope 微生物分析網站

網站已匯入 MicrobiomeAnalyst 匯出的阿茲海默症（AD）研究資料，展示 OTU 相對豐度分佈直方圖、菌門組成、Shannon / Observed / Chao1 多樣性、AD / Control 隨機森林分類與預測機率圓餅圖，並整理研究結論及未來研究建議。

## 專案結構

```text
microbe-analysis/
├── data/
│   └── raw/
│       ├── metadata.txt
│       ├── otu_abundance.txt
│       └── data_original.csv
├── data/processed/
│   ├── data_filtered.csv
│   ├── data_normalized.csv
│   └── AD_ml_table_genus_source.csv
├── docs/
│   ├── index.html
│   ├── styles.css
│   ├── dashboard.js
│   └── data/
│       ├── microbiome_data.json
│       ├── phylum_composition.json
│       └── alpha_comparison.json
├── results/tables/
├── results/figures/
├── scripts/
│   └── import_microbiome_tables.py
└── README.md
```

網站預設載入 86 個樣本、53 個由正規化豐度表轉為樣本內相對比例的 OTU 特徵，標籤為 AD 與 Control。菌門組成與 Chao1 組間比較引用 ZIP 中匯出的結果表。`data/processed/AD_ml_table_genus_source.csv` 是先前提供的 genus 層級分析表，供來源追溯；目前儀表板預設使用 ZIP 內的 OTU 數據。

公開儀表板：<https://nick250106.github.io/microbe-analysis/>

## 啟動網站

由專案根目錄執行：

```bash
python3 -m http.server 8000 --directory docs
```

瀏覽器開啟 `http://localhost:8000`。使用本地 HTTP 伺服器是為了讓瀏覽器可以載入 `docs/data/microbiome_data.json`。

## 單一檔案離線版本

執行：

```bash
python3 scripts/build_standalone.py
```

產生 `microbiome-dashboard-standalone.html`。此檔案已內嵌 CSS、JavaScript、研究 JSON、AD 圖示與隨機森林邏輯，可直接雙擊或拖入瀏覽器開啟，不需要本地伺服器。

## 更新資料

修改或替換來源的正規化 OTU、metadata、alpha 與菌門結果表後，從專案根目錄執行：

```bash
python3 scripts/import_microbiome_tables.py
```

網站也接受直接上傳 CSV 或 JSON 樣本物件陣列；模型特徵欄位使用 `g__` 或 `otu__` 前綴。模型需有兩個組別、至少 10 筆已標記樣本，且每組至少 4 筆。

## 限制

此專案沒有執行 DNA 萃取、定序、FASTQ 品質控制或按序列相似度進行 OTU 聚類；網站使用 MicrobiomeAnalyst 已篩選、正規化的 OTU 豐度。Alpha 多樣性顯示匯出檔的 Chao1 及由載入特徵計算的 Shannon / Observed。來源資料中的 `Sim_*` 臨床欄位是模擬數值。此資料標籤為 AD / Control，並非 Parkinson / Health；小樣本隨機森林只用於展示研究流程，不是經外部驗證的臨床模型，不能用來診斷或指導治療。

## 資料來源

- Zhuang et al., 2018：<https://pubmed.ncbi.nlm.nih.gov/29758946/>
- NCBI BioProject：<https://www.ncbi.nlm.nih.gov/bioproject/PRJNA554111>
- 分析流程參考：<https://github.com/hunglinchen2003/16s-microbiome-ml-practice>
- 研究對象：86 筆糞便微生物組樣本（43 AD / 43 Control）
