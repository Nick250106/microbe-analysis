const colors = ["#74a995", "#7da5b4", "#d2a66f", "#9a91b5", "#bd8c87"];
let analysis;
let phylumComposition = [];
let alphaComparisons = [];
const microbialFeature = name => name.startsWith("g__") || name.startsWith("otu__");
const microbialLabel = name => name.startsWith("g__") ? name.slice(3) : name.startsWith("otu__") ? name.slice(5) : name;

function escapeHtml(value) {
  return String(value).replace(/[&<>"']/g, char => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  })[char]);
}

function parseCsv(text) {
  const rows = [];
  let row = [], cell = "", quoted = false;
  for (let i = 0; i < text.length; i++) {
    const char = text[i];
    if (quoted) {
      if (char === '"' && text[i + 1] === '"') { cell += '"'; i++; }
      else if (char === '"') quoted = false;
      else cell += char;
    } else if (char === '"' && cell.length === 0) quoted = true;
    else if (char === ",") { row.push(cell); cell = ""; }
    else if (char === "\n" || char === "\r") {
      if (char === "\r" && text[i + 1] === "\n") i++;
      row.push(cell); cell = "";
      if (row.some(value => value.trim() !== "")) rows.push(row);
      row = [];
    } else cell += char;
  }
  if (quoted) throw new Error("CSV 格式錯誤：欄位引號未結束。");
  if (cell.length || row.length) { row.push(cell); if (row.some(value => value.trim())) rows.push(row); }
  if (rows.length < 2) throw new Error("CSV 必須至少包含標題列與一筆樣本資料。");
  const headers = rows[0].map(value => value.trim().replace(/^\uFEFF/, ""));
  if (new Set(headers).size !== headers.length) throw new Error("CSV 欄位名稱不可重複。");
  return rows.slice(1).map((cells, index) => {
    if (cells.length !== headers.length) throw new Error(`第 ${index + 2} 列欄位數與標題列不一致。`);
    return Object.fromEntries(headers.map((header, i) => [header, cells[i].trim()]));
  });
}

function validateData(rows) {
  if (!rows.length) throw new Error("資料集沒有樣本。");
  const featureNames = Object.keys(rows[0]).filter(microbialFeature);
  if (!featureNames.length) throw new Error("找不到菌種特徵欄位，請使用 g__ 或 otu__ 開頭的豐度欄位。");
  if (!("Group" in rows[0])) throw new Error("找不到 Group 分組欄位。");
  const sampleRows = rows.filter(row => row.Group || featureNames.some(feature => row[feature] !== ""));
  const valid = sampleRows.filter(row => row.Group);
  const inferenceRows = sampleRows.filter(row => !row.Group);
  const labels = [...new Set(valid.map(row => row.Group))];
  if (labels.length !== 2) throw new Error(`目前模型需要兩個已標記組別；目前找到 ${labels.length} 組。`);
  for (const [index, row] of sampleRows.entries()) {
    for (const feature of featureNames) {
      if (row[feature] === "") throw new Error(`樣本 ${row.SampleID || index + 1} 的 ${feature} 欄位缺值；請勿把缺值當成 0。`);
      const value = Number(row[feature]);
      if (!Number.isFinite(value) || value < 0) throw new Error(`樣本 ${row.SampleID || index + 1} 的 ${feature} 不是有效的非負數值。`);
      row[feature] = value;
    }
  }
  if (valid.length < 10 || labels.some(label => valid.filter(row => row.Group === label).length < 4)) {
    throw new Error("樣本數不足：總樣本至少 10 筆，且每組至少 4 筆。");
  }
  return { rows: valid, inferenceRows, featureNames, labels };
}

function rng(seed) {
  let state = seed >>> 0;
  return () => { state = (1664525 * state + 1013904223) >>> 0; return state / 4294967296; };
}
function shuffled(items, random) {
  const copy = items.slice();
  for (let i = copy.length - 1; i > 0; i--) {
    const j = Math.floor(random() * (i + 1));
    [copy[i], copy[j]] = [copy[j], copy[i]];
  }
  return copy;
}

function gini(rows, labels) {
  if (!rows.length) return 0;
  return 1 - labels.reduce((sum, label) => {
    const fraction = rows.filter(row => row.Group === label).length / rows.length;
    return sum + fraction * fraction;
  }, 0);
}

function fitTree(rows, features, labels, random) {
  const maxDepth = 5, minLeaf = 2, featureCount = Math.max(1, Math.floor(Math.sqrt(features.length)));
  function grow(records, depth) {
    const counts = labels.map(label => records.filter(row => row.Group === label).length);
    const prediction = labels[counts[1] > counts[0] ? 1 : 0];
    if (depth >= maxDepth || records.length < minLeaf * 2 || counts.includes(records.length)) return { prediction };
    const candidates = shuffled(features, random).slice(0, featureCount);
    let best;
    const parentImpurity = gini(records, labels);
    for (const feature of candidates) {
      const values = [...new Set(records.map(row => row[feature]))].sort((a, b) => a - b);
      if (values.length < 2) continue;
      const step = Math.max(1, Math.floor((values.length - 1) / 8));
      for (let i = 0; i < values.length - 1; i += step) {
        const threshold = (values[i] + values[i + 1]) / 2;
        const left = records.filter(row => row[feature] <= threshold);
        const right = records.filter(row => row[feature] > threshold);
        if (left.length < minLeaf || right.length < minLeaf) continue;
        const score = left.length / records.length * gini(left, labels) + right.length / records.length * gini(right, labels);
        if (!best || score < best.score) best = { feature, threshold, left, right, score };
      }
    }
    if (!best || parentImpurity - best.score < 1e-8) return { prediction };
    return {
      feature: best.feature, threshold: best.threshold,
      left: grow(best.left, depth + 1), right: grow(best.right, depth + 1)
    };
  }
  return grow(rows, 0);
}

function predictTree(tree, row) {
  let node = tree;
  while (node.feature) node = row[node.feature] <= node.threshold ? node.left : node.right;
  return node.prediction;
}

function runForest(rows, featureNames, labels, inferenceRows) {
  const random = rng(20261218);
  const training = [], testing = [];
  for (const label of labels) {
    const group = shuffled(rows.filter(row => row.Group === label), random);
    const testCount = Math.max(1, Math.round(group.length * 0.2));
    testing.push(...group.slice(0, testCount));
    training.push(...group.slice(testCount));
  }
  const trees = [];
  for (let i = 0; i < 41; i++) {
    const bootstrap = Array.from({ length: training.length }, () => training[Math.floor(random() * training.length)]);
    trees.push(fitTree(bootstrap, featureNames, labels, random));
  }
  function score(row) {
    const votes = labels.map(label => trees.filter(tree => predictTree(tree, row) === label).length / trees.length);
    return Object.fromEntries(labels.map((label, index) => [label, votes[index]]));
  }
  const predictions = testing.map(row => {
    const probabilities = score(row);
    const predicted = labels.reduce((best, label) => probabilities[label] > probabilities[best] ? label : best, labels[0]);
    return { row, probabilities, predicted };
  });
  const correct = predictions.filter(item => item.predicted === item.row.Group).length;
  const perClassRecall = labels.map(label => {
    const group = predictions.filter(item => item.row.Group === label);
    return group.filter(item => item.predicted === label).length / group.length;
  });
  const unlabeledPredictions = inferenceRows.map(row => {
    const probabilities = score(row);
    const predicted = labels.reduce((best, label) => probabilities[label] > probabilities[best] ? label : best, labels[0]);
    return { row, probabilities, predicted };
  });
  return { training, testing, predictions, unlabeledPredictions, accuracy: correct / testing.length, balancedAccuracy: perClassRecall.reduce((a, b) => a + b, 0) / labels.length, trees: trees.length };
}

function percentile(sorted, fraction) {
  return sorted[Math.min(sorted.length - 1, Math.floor((sorted.length - 1) * fraction))];
}
function summarize(values) {
  const sorted = values.slice().sort((a, b) => a - b);
  return { min: sorted[0], q1: percentile(sorted, .25), median: percentile(sorted, .5), q3: percentile(sorted, .75), max: sorted[sorted.length - 1] };
}
function diversity(row, features, metric) {
  if (metric === "Chao1" && Number.isFinite(Number(row.Chao1))) return Number(row.Chao1);
  const values = features.map(name => row[name]);
  if (metric === "Observed") return values.filter(value => value > 0).length;
  const total = values.reduce((sum, value) => sum + value, 0);
  return total ? -values.reduce((sum, value) => value > 0 ? sum + (value / total) * Math.log(value / total) : sum, 0) : 0;
}
function drawBoxplot(metric) {
  if (!analysis) return;
  const { rows, featureNames, labels } = analysis;
  const valuesByLabel = labels.map(label => rows.filter(row => row.Group === label).map(row => diversity(row, featureNames, metric)));
  const summaries = valuesByLabel.map(summarize);
  const all = summaries.flatMap(item => [item.min, item.max]);
  const low = Math.min(...all), high = Math.max(...all);
  const pad = (high - low || 1) * .12, lo = Math.max(0, low - pad), hi = high + pad;
  const W=520,H=210,left=48,right=10,top=10,bottom=32,plotW=W-left-right,plotH=H-top-bottom;
  const y=value=>top+(hi-value)/(hi-lo)*plotH;
  let svg=`<svg viewBox="0 0 ${W} ${H}" width="100%" height="100%" role="img" aria-label="${metric} 分組箱型圖">`;
  for(let i=0;i<5;i++){
    const value=lo+(hi-lo)*i/4, yy=y(value);
    svg+=`<line x1="${left}" y1="${yy}" x2="${W-right}" y2="${yy}" stroke="#edf1f0"/><text x="${left-8}" y="${yy+3}" text-anchor="end" font-size="8" fill="#9da8b1">${metric==="Observed"?Math.round(value):value.toFixed(2)}</text>`;
  }
  summaries.forEach((item,index)=>{
    const cx=left+plotW*(index+1)/(summaries.length+1), color=colors[index%colors.length], width=46;
    svg+=`<line x1="${cx}" y1="${y(item.min)}" x2="${cx}" y2="${y(item.q1)}" stroke="${color}"/><line x1="${cx}" y1="${y(item.q3)}" x2="${cx}" y2="${y(item.max)}" stroke="${color}"/><line x1="${cx-11}" y1="${y(item.min)}" x2="${cx+11}" y2="${y(item.min)}" stroke="${color}"/><line x1="${cx-11}" y1="${y(item.max)}" x2="${cx+11}" y2="${y(item.max)}" stroke="${color}"/><rect x="${cx-width/2}" y="${y(item.q3)}" width="${width}" height="${Math.max(1,y(item.q1)-y(item.q3))}" rx="3" fill="${color}" fill-opacity=".16" stroke="${color}" stroke-width="1.5"/><line x1="${cx-width/2}" y1="${y(item.median)}" x2="${cx+width/2}" y2="${y(item.median)}" stroke="${color}" stroke-width="2"/><text x="${cx}" y="${H-8}" text-anchor="middle" font-size="9" fill="#7f8d98">${escapeHtml(labels[index])}</text>`;
  });
  document.getElementById("boxplot").innerHTML=svg+"</svg>";
}

function renderComposition(group, level) {
  const { rows, featureNames } = analysis;
  if (level === "phylum" && phylumComposition.length) {
    document.getElementById("groupSelect").disabled=true;
    const largest = Math.max(...phylumComposition.map(item => Number(item.Percentage)));
    document.getElementById("compositionDescription").textContent = "研究匯出之整體菌門比例";
    document.getElementById("composition").innerHTML = phylumComposition.map(item => {
      const value=Number(item.Percentage);
      return `<div class="bar-row"><label>${escapeHtml(item.Taxa)}</label><div class="bar-track"><div class="bar-fill" style="width:${value/(largest||1)*100}%"></div></div><b>${value.toFixed(2)}%</b></div>`;
    }).join("");
    return;
  }
  document.getElementById("groupSelect").disabled=false;
  document.getElementById("compositionDescription").textContent = group === "both" ? "前 8 名 OTU 平均相對豐度" : `${escapeHtml(group)} 組前 8 名 OTU`;
  const cohort = group === "both" ? rows : rows.filter(row => row.Group === group);
  const means = featureNames.map(name => [microbialLabel(name), cohort.reduce((sum, row) => sum + row[name], 0) / cohort.length * 100])
    .sort((a, b) => b[1] - a[1]).slice(0, 8);
  document.getElementById("composition").innerHTML = means.map(([name, value]) => {
    const width=Math.min(100,value/(means[0][1]||1)*100);
    return `<div class="bar-row"><label>${escapeHtml(name)}</label><div class="bar-track"><div class="bar-fill" style="width:${width}%"></div></div><b>${value.toFixed(2)}%</b></div>`;
  }).join("");
}

function renderOtuDistribution() {
  const { rows, featureNames, labels } = analysis;
  const feature=document.getElementById("otuSelect").value;
  document.getElementById("otuLegend").innerHTML=labels.map((label,index)=>
    `<span><i class="dot" style="background:${colors[index%colors.length]}"></i>${escapeHtml(label)}</span>`
  ).join("");
  const bins=[
    {label:"0%",count:row=>row[feature]===0},
    {label:">0–0.1%",count:row=>row[feature]>0&&row[feature]<0.001},
    {label:"0.1–1%",count:row=>row[feature]>=0.001&&row[feature]<0.01},
    {label:"1–5%",count:row=>row[feature]>=0.01&&row[feature]<=0.05},
    {label:">5%",count:row=>row[feature]>0.05}
  ];
  const counts=labels.map(label=>{
    const group=rows.filter(row=>row.Group===label);
    return bins.map(bin=>group.filter(bin.count).length);
  });
  const maxCount=Math.max(1,...counts.flat());
  const axisMax=Math.max(4,Math.ceil(maxCount/4)*4);
  const W=640,H=230,left=42,right=12,top=12,bottom=42;
  const plotW=W-left-right,plotH=H-top-bottom,groupWidth=plotW/bins.length,barWidth=25;
  let svg=`<svg viewBox="0 0 ${W} ${H}" width="100%" height="100%" role="img" aria-label="${escapeHtml(microbialLabel(feature))} 相對豐度分佈直方圖">`;
  for(let tick=0;tick<=4;tick++){
    const value=axisMax*tick/4,yy=top+plotH-(value/axisMax)*plotH;
    svg+=`<line x1="${left}" y1="${yy}" x2="${W-right}" y2="${yy}" stroke="#edf1f0"/><text x="${left-8}" y="${yy+3}" text-anchor="end" font-size="8" fill="#9da8b1">${Math.round(value)}</text>`;
  }
  bins.forEach((bin,binIndex)=>{
    const center=left+groupWidth*(binIndex+.5);
    labels.forEach((label,labelIndex)=>{
      const count=counts[labelIndex][binIndex];
      const height=count/axisMax*plotH;
      const x=center+(labelIndex-(labels.length-1)/2)*(barWidth+3)-barWidth/2;
      const y=top+plotH-height;
      svg+=`<rect x="${x}" y="${y}" width="${barWidth}" height="${height}" rx="3" fill="${colors[labelIndex%colors.length]}"><title>${escapeHtml(label)}: ${count} samples</title></rect>`;
    });
    svg+=`<text x="${center}" y="${H-17}" text-anchor="middle" font-size="8" fill="#7f8d98">${bin.label}</text>`;
  });
  document.getElementById("otuDistributionChart").innerHTML=svg+"</svg>";
}

function renderTaxa() {
  const { rows, featureNames, labels } = analysis;
  const means = featureNames.map(name => {
    const groupMeans = labels.map(label => {
      const group = rows.filter(row => row.Group === label);
      return group.reduce((sum, row) => sum + row[name], 0) / group.length;
    });
    const diff = (groupMeans[1] - groupMeans[0]) * 100;
    const ratio = groupMeans[0] ? groupMeans[1] / groupMeans[0] : null;
    return { name: microbialLabel(name), diff, ratio };
  }).sort((a,b)=>Math.abs(b.diff)-Math.abs(a.diff)).slice(0,5);
  document.getElementById("ratioHeading").textContent=`${labels[1]} / ${labels[0]}`;
  document.getElementById("taxaRows").innerHTML=means.map((item,index)=>{
    const width=Math.min(45,Math.abs(item.diff)*3);
    const direction=item.diff>=0?"ad":"control";
    const ratio=item.ratio===null?"—":item.ratio.toFixed(2);
    return `<div class="taxa-row"><span class="taxon"><i style="background:${colors[index%colors.length]}"></i>${escapeHtml(item.name)}</span><div class="diff-bar"><span class="${direction}" style="--w:${width}%"></span></div><span class="fc">${item.diff>=0?"+":""}${item.diff.toFixed(2)}</span><span class="pval">${ratio}</span></div>`;
  }).join("");
}

function renderBiomarkers() {
  const clinical = ["Sim_HbA1c_pct","Sim_BMI","Sim_CRP_mg_L","Sim_Creatinine_mg_dL","Sim_LDL_mg_dL","Sim_SystolicBP_mmHg"];
  const labels = ["HbA1c","BMI","CRP","Creatinine","LDL","收縮壓"];
  const units = ["%","kg/m²","mg/L","mg/dL","mg/dL","mmHg"];
  const present=clinical.map((field,index)=>({field,index})).filter(item=>fieldExists(item.field));
  const average=field=>analysis.rows.reduce((sum,row)=>sum+Number(row[field]||0),0)/analysis.rows.length;
  document.getElementById("biomarkers").innerHTML=present.map(({field,index})=>
    `<div class="biomarker"><label>${labels[index]}</label><strong>${average(field).toFixed(index===1?1:2)}<small>${units[index]}</small></strong></div>`
  ).join("") || '<div class="metric-placeholder">資料未包含臨床指標欄位</div>';
}
function fieldExists(name) { return analysis.rows.some(row => row[name] !== undefined && row[name] !== ""); }

function renderModel() {
  const result=runForest(analysis.rows,analysis.featureNames,analysis.labels,analysis.inferenceRows);
  analysis.model=result;
  document.getElementById("modelMetrics").innerHTML=`
    <div><label>訓練樣本</label><strong>${result.training.length}</strong></div>
    <div><label>測試樣本</label><strong>${result.testing.length}</strong></div>
    <div><label>測試準確率</label><strong>${(result.accuracy*100).toFixed(1)}<small>%</small></strong></div>
    <div><label>平衡準確率</label><strong>${(result.balancedAccuracy*100).toFixed(1)}<small>%</small></strong></div>`;
  document.getElementById("modelDescription").textContent=`${result.trees} 棵樹；${analysis.featureNames.length} 個菌種特徵；固定種子分層 80/20 切分`;
  const select=document.getElementById("predictionSelect");
  analysis.allPredictions=[...result.predictions,...result.unlabeledPredictions];
  select.innerHTML=analysis.allPredictions.map((item,index)=>`<option value="${index}">${escapeHtml(item.row.SampleID||`樣本 ${index+1}`)}${item.row.Group?" · 測試集":" · 新樣本"}</option>`).join("");
  select.onchange=renderPrediction;
  renderPrediction();
}

function renderPrediction() {
  if (!analysis?.model) return;
  const prediction=analysis.allPredictions[Number(document.getElementById("predictionSelect").value)||0];
  if (!prediction) return;
  const values=analysis.labels.map(label=>({label,probability:prediction.probabilities[label]}));
  const firstPercent=values[0].probability*100;
  const firstAngle=values[0].probability*360;
  const pieLabel=values.map(item=>`${item.label} ${(item.probability*100).toFixed(1)}%`).join(", ");
  document.getElementById("predictionResult").innerHTML=`
    <div class="prediction-summary"><span>預測分類</span><strong>${escapeHtml(prediction.predicted)}</strong><small>${prediction.row.Group?`實際標籤：${escapeHtml(prediction.row.Group)}`:"未提供實際標籤"}</small></div>
    <div class="prediction-visuals">
      <div class="probability-pie" role="img" aria-label="預測機率：${escapeHtml(pieLabel)}" style="background:conic-gradient(${colors[0]} 0deg ${firstAngle}deg,${colors[1]} ${firstAngle}deg 360deg)"><div class="pie-center"><strong>${firstPercent.toFixed(0)}%</strong><small>${escapeHtml(values[0].label)}</small></div></div>
      <div class="probability-list">${values.map((item,index)=>`<div class="probability-row"><label><i class="dot" style="background:${colors[index%colors.length]}"></i>${escapeHtml(item.label)}</label><div class="bar-track"><div class="bar-fill ${index===1?"blue":""}" style="width:${item.probability*100}%"></div></div><b>${(item.probability*100).toFixed(1)}%</b></div>`).join("")}</div>
    </div>`;
}

function updateDashboard(records, uploaded = false) {
  const parsed=validateData(records);
  analysis=parsed;
  if (uploaded) {
    phylumComposition=[];
    alphaComparisons=[];
  }
  renderDashboard();
  document.getElementById("datasetStatus").textContent=`${parsed.rows.length} 筆樣本 · ${parsed.featureNames.length} 個菌種特徵${uploaded?" · 已上傳":""}`;
}

function renderDashboard() {
  const { rows, featureNames, labels }=analysis;
  const averageShannon=rows.reduce((sum,row)=>sum+diversity(row,featureNames,"Shannon"),0)/rows.length;
  document.getElementById("sampleCount").textContent=rows.length;
  document.getElementById("featureCount").textContent=featureNames.length;
  document.getElementById("shannonMean").textContent=averageShannon.toFixed(2);
  document.getElementById("groupCount").textContent=labels.length;
  document.getElementById("datasetStatus").textContent=`${rows.length} 筆樣本 · ${featureNames.length} 個菌種特徵`;
  const comparison=alphaComparisons.find(item=>/AD/i.test(item.Comparison||"")&&/Control/i.test(item.Comparison||""));
  document.getElementById("alphaTestNote").textContent=comparison
    ? `來源分析 Chao1 ${comparison.Comparison}：adjusted p = ${Number(comparison.AdjustedPValue).toFixed(5)}`
    : "此資料未附 alpha 多樣性組間檢定結果。";
  document.querySelector(".chart-legend").innerHTML=labels.map((label,index)=>`<span><i class="dot" style="background:${colors[index%colors.length]}"></i>${escapeHtml(label)}</span>`).join("");
  document.querySelector("#groupSelect").innerHTML='<option value="both">全部組別</option>'+labels.map(label=>`<option value="${escapeHtml(label)}">${escapeHtml(label)}</option>`).join("");
  const phylumOption=document.querySelector('#compositionLevel option[value="phylum"]');
  phylumOption.disabled=phylumComposition.length===0;
  if (phylumOption.disabled) document.getElementById("compositionLevel").value="otu";
  const renderSelectedComposition=()=>{
    renderComposition(document.getElementById("groupSelect").value,document.getElementById("compositionLevel").value);
  };
  document.getElementById("groupSelect").onchange=renderSelectedComposition;
  document.getElementById("compositionLevel").onchange=renderSelectedComposition;
  const otuSelect=document.getElementById("otuSelect");
  otuSelect.innerHTML=featureNames.map(name=>`<option value="${escapeHtml(name)}">${escapeHtml(microbialLabel(name))}</option>`).join("");
  otuSelect.onchange=renderOtuDistribution;
  document.querySelectorAll("#metricSwitch button[data-metric='Chao1']").forEach(button=>{
    button.disabled=!rows.every(row=>Number.isFinite(Number(row.Chao1)));
  });
  renderSelectedComposition();
  renderOtuDistribution();
  renderTaxa();
  renderBiomarkers();
  drawBoxplot("Shannon");
  renderModel();
}

async function loadMicrobeData(file) {
  const error=document.getElementById("uploadError");
  error.textContent="";
  try {
    let data;
    if (file) {
      const text=await file.text();
      data=file.name.toLowerCase().endsWith(".json") ? JSON.parse(text) : parseCsv(text);
    } else {
      const [response,phylumResponse,alphaResponse]=await Promise.all([
        fetch("./data/microbiome_data.json"),
        fetch("./data/phylum_composition.json"),
        fetch("./data/alpha_comparison.json")
      ]);
      if (!response.ok) throw new Error(`無法讀取微生物數據 (HTTP ${response.status})。`);
      data=await response.json();
      if (!phylumResponse.ok) throw new Error(`無法讀取菌門組成數據 (HTTP ${phylumResponse.status})。`);
      phylumComposition=await phylumResponse.json();
      if (!Array.isArray(phylumComposition) || phylumComposition.some(item=>!item || typeof item.Taxa!=="string" || !Number.isFinite(Number(item.Percentage)))) {
        throw new Error("菌門組成數據格式不正確。");
      }
      if (!alphaResponse.ok) throw new Error(`無法讀取 alpha 多樣性比較數據 (HTTP ${alphaResponse.status})。`);
      alphaComparisons=await alphaResponse.json();
      if (!Array.isArray(alphaComparisons) || alphaComparisons.some(item=>!item || typeof item.Comparison!=="string" || !Number.isFinite(Number(item.AdjustedPValue)))) {
        throw new Error("Alpha 多樣性比較數據格式不正確。");
      }
    }
    if (!Array.isArray(data) || data.some(row=>!row || typeof row!=="object" || Array.isArray(row))) {
      throw new Error("JSON 資料必須是由樣本物件組成的陣列。");
    }
    updateDashboard(data,Boolean(file));
  } catch (reason) {
    error.textContent=reason instanceof Error ? reason.message : "資料載入失敗。";
    if (!analysis) document.getElementById("datasetStatus").textContent="資料載入失敗";
  }
}

document.querySelectorAll("#metricSwitch button").forEach(button=>button.addEventListener("click",()=>{
  document.querySelectorAll("#metricSwitch button").forEach(item=>item.classList.remove("active"));
  button.classList.add("active");
  drawBoxplot(button.dataset.metric);
}));
document.getElementById("csvUpload").addEventListener("change",event=>{
  const file=event.target.files?.[0];
  if(file) loadMicrobeData(file);
});
document.getElementById("exportBtn").addEventListener("click",()=>{
  const toast=document.getElementById("toast");
  toast.classList.add("show");
  setTimeout(()=>toast.classList.remove("show"),2200);
});

loadMicrobeData();
