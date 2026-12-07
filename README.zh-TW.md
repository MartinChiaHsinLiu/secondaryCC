# secondaryCC

**病例對照組學資料的穩健次要迴歸分析**

[English](README.md) · 繁體中文

病例對照研究的資料常被拿來回答和疾病本身無關的問題，例如「每個脂質如何隨年齡、性別或 BMI 變化？」。但病例是刻意抽樣的，所以只要這個測量值本身就能預測疾病，直接在病例對照樣本上做迴歸就會得到有偏誤的答案。**secondaryCC** 同時使用病例與對照，估計連續型**次要表型**（secondary outcome，例如脂質、代謝物或其他定量的組學特徵）對共變數的族群迴歸，而且不需要假設迴歸誤差的分配。

它實作 Wei、Carroll、Müller、Van Keilegom 與 Chatterjee（2013，*Journal of the Royal Statistical Society B*）提出的估計方法，並加上只進入疾病模型的共變數、可對 `SummarizedExperiment` 的每個特徵逐一分析的函數，以及漸近與拔靴法標準誤。

```r
library(secondaryCC)
fit <- secondaryFit(y, x, d, prevalence = 0.01)    # 單一次要表型
res <- secondaryFitSE(se, case = "status",         # 對 SummarizedExperiment
    covariates = c("age", "sex"))                  # 的每個特徵逐一分析
```

**狀態。** 開發版 0.99.0，尚未上架 Bioconductor 或 CRAN；請見[安裝](#安裝)。

[何時使用](#何時使用-secondarycc) · [安裝](#安裝) · [快速上手](#快速上手) · [使用方式](#使用方式) · [假設與限制](#假設與限制) · [驗證](#驗證) · [引用](#引用)

## 何時使用 secondaryCC

### 情境

你手上有一個病例對照樣本，例如 400 位患者與 400 位非患者，每位參與者都有組學測量。這個研究原本是為了比較病例與對照而設計的。現在你想描述樣本所來自的**族群**：某個脂質如何隨年齡、性別、BMI 或基因型變化。那個脂質就是次要表型。

樣本並不是族群的隨機抽樣。病例被超額抽樣，而且當脂質本身就能預測疾病時，它在樣本內與共變數的關係，就會和它在族群中的關係不同。常見的分析方式各有代價：

| 分析方式 | 使用的資料 | 問題 |
|---|---|---|
| 對全部樣本做一般迴歸（合併分析） | 病例與對照 | 只要次要表型本身能預測疾病就會有偏誤 |
| 只用對照組做一般迴歸 | 對照 | 疾病罕見時大致有效，但丟掉了病例，估計較不精準 |
| **secondaryCC** | 病例與對照，重新加權 | 校正抽樣方式，並用上所有樣本 |

### 典型用法

| 你想知道 | `y` | `x` | 函數 |
|---|---|---|---|
| 在某個病例對照研究背後的族群中，脂質如何隨年齡、性別或 BMI 變化 | 脂質（取對數） | 年齡、性別、BMI | `secondaryFit()` |
| 數百個脂質或代謝物中，哪些與某個共變數有關 | 資料矩陣的每一列 | `colData` 中的共變數 | `secondaryFitSE()` |
| 某個基因變異是否改變分子性狀 | 該性狀 | 基因型劑量，加上年齡與性別 | 兩者皆可 |

會影響疾病風險、但不直接作用於次要表型的危險因子，可以透過 `z`（`secondaryFit()`）或 `diseaseCovariates`（`secondaryFitSE()`）加入疾病模型。

你需要具備：

- 每位參與者一列資料，包含病例狀態（0 或 1）、次要表型（數值，使用到的列不可有遺漏值）與共變數；
- 病例與對照是從來源族群分別抽出的，例如病例對照研究或巢式病例對照研究；
- 來源族群的疾病盛行率（登記資料、原始世代或已發表的統計），或疾病本身罕見。

### 該用哪個版本？

| 你知道什麼 | 版本 | 呼叫方式 |
|---|---|---|
| 來源族群的疾病盛行率 | 已知盛行率版（一般版），疾病多常見都適用 | `secondaryFit(y, x, d, prevalence = 0.05)` |
| 不知道盛行率，但疾病罕見（約 1% 或更低） | 罕見疾病近似版 | `secondaryFit(y, x, d)` |
| 不知道盛行率，疾病也不罕見 | 兩個版本都沒有保證；請用已知盛行率版掃過一段合理的盛行率範圍，並報告估計值移動多少（[範例](#對盛行率做敏感度分析)） | `secondaryFit(y, x, d, prevalence = p)` |

盛行率指的是**來源族群**中病例的比例，不是你樣本中病例的比例；後者由研究設計決定（1:1 的研究就是 50%）。

### 效果如何

每一列都是真值已知的模擬或重抽樣研究（細節見[驗證](#驗證)）。

| 設定 | 結果 |
|---|---|
| 依論文設計的模擬：疾病罕見（約 1%）、150 或 500 位病例與同樣人數的對照、常態誤差、斜率為 1 | 平均估計值 0.97–1.00；95% 信賴區間涵蓋率 0.91–0.98；均方誤差比只用對照組小 1.7–2.1 倍 |
| 含有只進入疾病模型的共變數 `z` 的模擬（盛行率 7.8%，400 + 400） | 納入 `z`：平均 0.987，涵蓋率 0.945。合併分析：平均 1.146，涵蓋率 0.81 |
| NHANES 真實資料：log HDL 對 BMI、年齡與性別（含曲線項）；糖尿病 13.9%；從 10,481 位成人重抽 400 + 400，真值 = 全體成人的迴歸 | 已知盛行率版：相對偏誤最多約 10%，涵蓋率 0.945–0.98，均方誤差比反機率加權小 1.21–1.84 倍。合併分析：年齡係數的偏誤達 35%，涵蓋率 0.81 |
| PROMIS 脂質體學真實資料：365 個脂質對年齡與性別；糖尿病 38.2%；一份 400 + 400 的樣本 | 對這些脂質，女性係數的均方根誤差：0.035（已知盛行率版）、0.063（只用對照組）。這個常見疾病加上 1:1 抽樣，病例只是輕度超額抽樣，所以合併分析也很接近（0.035） |

下面的快速上手會在你自己的電腦上做同類的比較。

### 什麼時候不適合

- 樣本不是依疾病狀態抽出的（世代研究或隨機樣本）：用一般迴歸即可。
- 問題本身是關於疾病，例如某個脂質能否預測疾病：用邏輯斯迴歸。secondaryCC 回答的是次要問題。
- 次要表型是二元、計數或存活時間，或它的平均不是共變數的線性函數：目前只支援平均為線性的連續型次要表型。
- 次要表型的變異隨共變數改變：方法假設誤差與共變數獨立。Ma 與 Carroll（2016）提出的估計方法不需要這個假設，也不需要已知盛行率或罕見疾病；本套件沒有實作。
- 配對設計：個別配對，以及論文第 4.2 節的頻率配對加權，都尚未實作。

### 判斷流程

1. 病例與對照是否分別抽樣？如果不是，用一般迴歸。
2. 次要表型是否為連續型，平均為線性，而且誤差的變異不隨共變數改變？如果不是，見上面的清單。
3. 是否知道來源族群的盛行率？知道就用已知盛行率版。
4. 不知道的話，疾病是否罕見（約 1% 或更低）？是的話用罕見疾病近似版。
5. 否則，用已知盛行率版掃過一段合理的盛行率範圍。
6. 與只用對照組的迴歸 `lm(y ~ x, subset = d == 0)` 比較。疾病罕見時兩者應在抽樣誤差內一致；secondaryCC 的標準誤通常較小。

## 安裝

secondaryCC 需要 R 4.3.0 或更新版本。Bioconductor 的相依套件（SummarizedExperiment、BiocParallel 與 S4Vectors）會一併安裝。

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MartinChiaHsinLiu/secondaryCC")
```

若要連 vignette 一起建置，加上 `build_vignettes = TRUE, dependencies = TRUE`。若要從本機複本安裝，先裝好上述三個 Bioconductor 套件，再複製（clone）這個儲存庫並執行 `R CMD INSTALL secondaryCC`。

## 快速上手

下面的程式碼模擬一個世代，其中疾病風險取決於脂質 `y` 與共變數 `x`；從中抽出 200 位病例與 200 位對照，再估計 `y` 對 `x` 的迴歸。真正的斜率是 1。亂數有設定種子，所以你應該會看到相同的輸出。

```r
library(secondaryCC)

## Simulate a cohort in which the disease risk depends on the lipid y and on
## a covariate x, and draw a case-control sample from it. The true slope of
## y on x is 1.
simulateStudy <- function(N = 1e5, nCases = 200, nControls = 200) {
    x <- runif(N)
    y <- x + rnorm(N)
    d <- rbinom(N, 1, plogis(-5.5 + x + 0.5 * y))
    keep <- c(sample(which(d == 1), nCases), sample(which(d == 0), nControls))
    list(y = y[keep], x = cbind(x = x[keep]), d = d[keep],
        prevalence = mean(d))
}

set.seed(2024)
cc <- simulateStudy()
cc$prevalence                       # disease prevalence in the cohort
#> [1] 0.01045
fit <- secondaryFit(cc$y, cc$x, cc$d, prevalence = cc$prevalence)
fit
#> Secondary regression from case-control data (known prevalence 0.01045)
#> Controls: 200  Cases: 200 
#>                Estimate        SE
#> (Intercept) -0.02133902        NA
#> x            1.13500778 0.1620465
```

斜率估計值是 1.14，標準誤 0.16。單一樣本會有隨機波動，所以下面的程式碼在 200 個全新的世代上重複這個研究，並用三種分析方式處理同樣的病例對照樣本：

```r
set.seed(1)
slopes <- vapply(seq_len(200), function(i) {
    cc <- simulateStudy()
    c(pooled = unname(coef(lm(cc$y ~ cc$x))[2]),
        controls = unname(coef(lm(cc$y[cc$d == 0] ~ cc$x[cc$d == 0, ]))[2]),
        secondaryCC = secondaryFit(cc$y, cc$x, cc$d,
            prevalence = cc$prevalence)$coefficients[["x"]])
}, numeric(3))
round(rbind(mean = rowMeans(slopes), sd = apply(slopes, 1, sd),
    rmse = sqrt(rowMeans((slopes - 1)^2))), 3)
#>      pooled controls secondaryCC
#> mean  1.180    0.987       1.012
#> sd    0.187    0.262       0.187
#> rmse  0.259    0.262       0.186
```

合併分析往上偏誤（平均 1.18）。只用對照組沒有偏誤，但變異大（標準差 0.26）。secondaryCC 沒有偏誤（平均 1.01），標準差為 0.19，所以均方根誤差最小。

## 使用方式

### 單一次要表型：`secondaryFit()`

```r
secondaryFit(y, x, d, z = NULL, prevalence = NULL, B = 0L,
    tol = 1e-8, maxit = 50L)
```

| 參數 | 說明 |
|---|---|
| `y` | 數值向量，次要表型（例如取過對數的脂質豐度）。 |
| `x` | 共變數的數值向量或矩陣，不含截距欄。欄名會成為係數名稱；沒有欄名時依序稱為 `x1`、`x2` 等。因子請先展開成指示變數欄。 |
| `d` | 病例狀態，對照為 0，病例為 1；兩組都必須出現。 |
| `z` | 選用，只進入疾病模型的共變數（數值向量或矩陣）。見[只進入疾病模型的共變數 z](#只進入疾病模型的共變數-z)。 |
| `prevalence` | `NULL` 表示罕見疾病近似版；填入來源族群的疾病盛行率（0 到 1 之間的數字）則是已知盛行率版。 |
| `B` | 分層拔靴法的重抽次數；0 表示不做。 |
| `tol`、`maxit` | 收斂容許誤差，以及牛頓迭代的最大次數。 |

`y`、`x`、`d`、`z` 都不可以有遺漏值，請先移除不完整的列。函數回傳一個 `secondaryFit` 類別的物件，是包含下列元素的 list：

| 元素 | 內容 |
|---|---|
| `coefficients` | 次要迴歸的截距與斜率。 |
| `vcov` | 斜率的漸近共變異數矩陣（論文定理 1）。 |
| `disease` | 疾病模型的估計值：`kappa`、`theta0`（罕見疾病近似版為 `NA`）、`thetaY`，以及各共變數的效應。 |
| `converged`、`iterations` | 牛頓迭代是否收斂，以及使用的次數。 |
| `n`、`prevalence` | 對照與病例的人數，以及輸入的盛行率。 |
| `bootstrap`、`vcovBoot` | 拔靴法的重抽估計值及其共變異數矩陣，只在 `B > 0` 時才有。 |

#### 如何解讀結果

斜率是族群中 `y` 對 `x` 的迴歸。截距沒有漸近標準誤，因為定理 1 只涵蓋斜率；需要的話請用拔靴法。在 `fit$disease` 中，`thetaY` 是 `y` 每增加一單位，疾病對數勝算比的變化。當它明顯不為 0（如這個例子，真值為 0.5），表示病例對照抽樣會扭曲直接的迴歸，校正就有意義；當它接近 0，表示在共變數之外，次要表型不帶有關於疾病的資訊，各種分析方式的結果會一致。使用估計值之前，請先確認 `fit$converged`。

#### 信賴區間

目前沒有 `confint()` 方法；請用係數與 `vcov` 自行計算 Wald 信賴區間：

```r
beta <- fit$coefficients[-1]
seBeta <- sqrt(diag(fit$vcov))
cbind(estimate = beta, lower = beta - 1.96 * seBeta,
    upper = beta + 1.96 * seBeta)
#>   estimate     lower    upper
#> x 1.135008 0.8173967 1.452619
fit$disease
#>      kappa     theta0     thetaY          x 
#> -0.6319978 -5.1890209  0.4436911  0.5102042
```

#### 拔靴法

設定 `B` 會分別對病例與對照重抽並重新估計。結果會多出一欄 `Boot SE`（含截距），重抽的估計值保存在 `fit$bootstrap`。拔靴法在單一程序中執行，要做 `B` 次重新估計；見[計算成本](#計算成本)。

```r
set.seed(1)
fitBoot <- secondaryFit(cc$y, cc$x, cc$d, prevalence = cc$prevalence, B = 200)
fitBoot
#> Secondary regression from case-control data (known prevalence 0.01045)
#> Controls: 200  Cases: 200 
#>                Estimate        SE    Boot SE
#> (Intercept) -0.02133902        NA 0.09459294
#> x            1.13500778 0.1620465 0.15665382
```

#### 只進入疾病模型的共變數 z

有些共變數會提高疾病風險，但不直接作用於次要表型，例如基因風險分數，或在給定 `x` 之後與該脂質無關的臨床危險因子。把它們放進 `z`：它們會進入疾病模型（描述抽樣如何扭曲資料），但不進入 `y` 的迴歸。與 `y` 有關的共變數則應該放在 `x`。

```r
set.seed(1)
N <- 2e5
x <- runif(N)
z <- 0.8 * x + rnorm(N, sd = 0.5)       # raises the disease risk, not y
y <- x + rnorm(N)
d <- rbinom(N, 1, plogis(-4 + x + 0.5 * y + z))
keep <- c(sample(which(d == 1), 400), sample(which(d == 0), 400))
fitZ <- secondaryFit(y[keep], cbind(x = x[keep]), d[keep],
    z = cbind(z = z[keep]), prevalence = mean(d))
fitZ
#> Secondary regression from case-control data (known prevalence 0.078035)
#> Controls: 400  Cases: 400 
#>               Estimate        SE
#> (Intercept) 0.08920631        NA
#> x           0.95949249 0.1246234
round(fitZ$disease, 2)
#>  kappa theta0 thetaY      x      z 
#>  -1.53  -4.00   0.49   0.89   1.15
```

在[效果如何](#效果如何)摘要的模擬中，不放 `z` 只讓平均估計值稍有變化（0.981，而不是 0.987），合併分析則是 1.146。

#### 對盛行率做敏感度分析

盛行率不確定時，請用已知盛行率版掃過一段合理的範圍，並和罕見疾病近似版比較。這個模擬世代的真實盛行率是 0.010。

```r
sens <- data.frame(prevalence = c(0.005, 0.01, 0.02, 0.05))
sens$slope <- vapply(sens$prevalence, function(p) {
    secondaryFit(cc$y, cc$x, cc$d, prevalence = p)$coefficients[["x"]]
}, numeric(1))
sens$slope <- round(sens$slope, 3)
sens
#>   prevalence slope
#> 1      0.005 1.132
#> 2      0.010 1.135
#> 3      0.020 1.140
#> 4      0.050 1.156
rare <- secondaryFit(cc$y, cc$x, cc$d)$coefficients[["x"]]
round(rare, 3)                      # rare-disease approximation
#> [1] 1.129
```

在這個十倍的盛行率範圍內，斜率只移動 0.024，而標準誤是 0.16。如果你的結論在這樣的範圍內都站得住，盛行率的不確定性就不會影響它們。

### 大量特徵：`secondaryFitSE()`

```r
secondaryFitSE(se, case, covariates, diseaseCovariates = NULL, assay = 1L,
    prevalence = NULL, BPPARAM = BiocParallel::bpparam())
```

| 參數 | 說明 |
|---|---|
| `se` | 一個 `SummarizedExperiment`；特徵（脂質）在列，樣本在欄。 |
| `case` | `colData` 中病例狀態的欄位名稱，編碼為 0/1 或 `FALSE`/`TRUE`。 |
| `covariates` | `colData` 中作為 `x` 的欄位名稱。因子會用 `model.matrix()` 展開，所以因子 `sex` 會產生欄位 `sexM`。 |
| `diseaseCovariates` | 選用，`colData` 中只進入疾病模型的欄位名稱（即 `z`）。 |
| `assay` | assay 的名稱或索引。 |
| `prevalence` | 與 `secondaryFit()` 相同。 |
| `BPPARAM` | `BiocParallelParam` 物件，例如 `MulticoreParam(4)` 或 `SerialParam()`。 |

資料矩陣的每一列會依序當作次要表型分析。結果是一個 `DataFrame`，每個特徵與每個共變數項目一列，欄位為 `feature`、`term`、`estimate`、`se`（漸近）、`statistic`（Wald z）、`pvalue`、`nControls`、`nCases` 與 `converged`。p 值沒有針對特徵數目做校正。

```r
library(SummarizedExperiment)
set.seed(1)
N <- 1e5
bmi <- runif(N)
sex <- factor(sample(c("F", "M"), N, replace = TRUE))
lipids <- rbind(
    "PC 34:1" = bmi + 0.3 * (sex == "M") + rnorm(N),
    "PE 36:2" = 0.5 * bmi + rnorm(N),
    "TG 52:2" = rnorm(N))
status <- rbinom(N, 1, plogis(-5 + bmi + 0.5 * lipids["PC 34:1", ]))
idx <- c(sample(which(status == 1), 150), sample(which(status == 0), 150))
se <- SummarizedExperiment(
    assays = list(lipid = lipids[, idx]),
    colData = DataFrame(status = status[idx], bmi = bmi[idx], sex = sex[idx]))

res <- secondaryFitSE(se, case = "status", covariates = c("bmi", "sex"),
    BPPARAM = BiocParallel::SerialParam())
res <- as.data.frame(res)
res$padj <- p.adjust(res$pvalue, method = "BH")
res[, c("feature", "term", "estimate", "se", "pvalue", "padj", "nCases")]
#>   feature term   estimate        se       pvalue         padj nCases
#> 1 PC 34:1  bmi 1.31827622 0.1932618 9.028753e-12 5.417252e-11    150
#> 2 PC 34:1 sexM 0.19619982 0.1109494 7.699870e-02 1.539974e-01    150
#> 3 PE 36:2  bmi 0.55872006 0.1915367 3.533706e-03 1.060112e-02    150
#> 4 PE 36:2 sexM 0.02378292 0.1096618 8.283057e-01 8.283057e-01    150
#> 5 TG 52:2  bmi 0.16135363 0.1998045 4.193454e-01 6.290180e-01    150
#> 6 TG 52:2 sexM 0.02538529 0.1119951 8.206848e-01 8.283057e-01    150
```

特徵、病例狀態或共變數有遺漏值的樣本，只會在該特徵的分析中被排除；`nControls` 與 `nCases` 回報實際使用的人數。無法估計的特徵會得到 `NA` 的估計值與 `converged = FALSE`，不會中斷整個分析。`secondaryFitSE()` 只提供漸近標準誤；若要拔靴法標準誤，請對你挑出的特徵執行 `secondaryFit(..., B = 200)`。

分析前請先把豐度取對數（PROMIS 驗證使用的是訊號除以總訊號後取自然對數）：模型需要誤差的變異不隨共變數改變，這個條件在對數尺度上比在原始強度上更合理。

### 計算成本

這個方法會把每個樣本和其他所有樣本比較，所以會建立一個 n × n 的權重矩陣：計算時間的增加比樣本數 n（病例加對照）的平方稍快一些，樣本較大時記憶體則是 n 加倍就變成四倍。下表是一次估計（含漸近標準誤）的成本，一個共變數，病例與對照人數相等，在 2 核心的雲端機器與 R 4.3.3 上量測。時間會因每次執行與機器而異。

| 樣本數 (n) | 已知盛行率版 | 罕見疾病近似版 | 額外記憶體 |
|---|---|---|---|
| 200 | 0.08 秒 | 0.05 秒 | 33 MB |
| 400 | 0.27 秒 | 0.18 秒 | 40 MB |
| 800 | 1.4 秒 | 0.9 秒 | 71 MB |
| 1,600 | 5.3 秒 | 3.6 秒 | 271 MB |
| 3,200 | 26 秒 | 17 秒 | 1.0 GB |
| 6,400 | 117 秒 | 88 秒 | 3.9 GB |

共變數越多越慢：在 n = 800 時，三個共變數的估計約為單一共變數的 1.7 倍，五個共變數約為 2.4 倍。拔靴法每重抽一次，在 n = 400 約 0.14 秒，在 n = 800 約 0.6 秒，所以 `B = 200` 大約要 30 秒與 2 分鐘。

`secondaryFitSE()` 是一個特徵接著一個特徵估計，所以 365 個脂質、800 個樣本、三個共變數，在單一程序中大約需要 10 到 15 分鐘。可以用 `BPPARAM` 把特徵分散到多個程序；估計過程不使用亂數，所以平行運算後端不會改變結果。

## 假設與限制

| 假設 | 實務上的意思 | 如何檢查 |
|---|---|---|
| 依疾病狀態抽樣 | 病例與對照是從同一個來源族群分別抽出的。 | 研究設計。 |
| 平均為線性、誤差獨立 | `y = α + xβ + ε`，其中 `ε` 與 `x`、`z` 獨立，分配不限。`y` 在迴歸線周圍的變異不隨共變數改變。 | 把只用對照組的迴歸殘差對每個共變數作圖。 |
| 邏輯斯疾病模型 | 疾病的對數勝算是 `y`、`x`、`z` 的線性函數。 | 估計 `glm(d ~ y + x)`，有曲線關係時把項目加到 `x` 或 `z`。 |
| 在給定 `x` 下 `z` 與 `y` 無關 | `z` 中的共變數只作用於疾病風險。 | 在對照組中以 `x` 與 `z` 對 `y` 迴歸；`z` 不應該有額外貢獻。 |
| 疾病罕見或已知盛行率 | 罕見疾病近似版需要約 1% 或更低；已知盛行率版需要正確的盛行率。 | [對盛行率做敏感度分析](#對盛行率做敏感度分析)。 |

驗證時除了上述假設之外還觀察到：

- **偏態誤差，且疾病強烈依賴次要表型。** 在右偏（gamma）誤差、`thetaY` 為 0.25 或更大的設定下，我們沒有重現論文報告的效率提升：500 位病例與 500 位對照時，`thetaY` = 0.25 的均方誤差和只用對照組的迴歸差不多，`thetaY` = 0.5 時則更大（依版本是 2.3 到 3.6 倍）。罕見疾病近似版在那裡也有偏誤（真實斜率為 1，平均為 0.835），因為當部分病例的風險很高時，這個近似就不成立；已知盛行率版則沒有偏誤（平均 0.979）。我們找不到與論文結果不同的原因。
- **模型設定錯誤。** 在一次 NHANES 執行中，線性設定忽略了 BMI 與年齡的曲線關係，已知盛行率版的 BMI 係數偏誤為 13.9%，信賴區間的涵蓋率只有 0.78；需要較少模型假設的反機率加權則只差 2.0%，涵蓋率 0.955。請檢查模型，並和只用對照組的迴歸比較。
- **小樣本。** 在論文設計、150 位病例與 150 位對照、常態誤差下，名目 95% 信賴區間的涵蓋率為 0.91–0.94，略低於名目水準。

尚未實作：論文第 4.2 節的頻率配對（分層）加權、個別配對設計、非線性平均模型、二元或設限的次要表型、論文 Remark 1 的 M 估計式分數，以及截距的漸近標準誤。漸近標準誤是本套件自行對論文定理 1 做的插入法實作；已與拔靴法及蒙地卡羅標準差核對過。

## 驗證

程式、紀錄與完整表格都在 [`dev/`](dev)；[`dev/validation.md`](dev/validation.md) 有執行指令。摘要如下：

1. **重現論文的模擬**（Wei 等人的表 1 與表 2，疾病罕見，150 或 500 位病例與同樣人數的對照）。在常態誤差下，以及疾病不依賴次要表型時的偏態誤差下，平均值、標準差、涵蓋率與效率都和論文一致；我們使用 150–200 組資料，而不是 1,000 組。在這些設定下，漸近標準誤與蒙地卡羅標準差相差約 10% 以內。例外情形見[假設與限制](#假設與限制)。
2. **只進入疾病模型的共變數**是本套件在論文設定上的延伸：用 200 組資料的模擬顯示估計值沒有明顯偏誤，漸近標準誤與蒙地卡羅標準差一致（見[效果如何](#效果如何)）。
3. **真值已知的真實資料。** 把整個研究族群當作真值，反覆從中抽出 400 位病例與 400 位對照：NHANES 成人（HDL 膽固醇、糖尿病）與 PROMIS 脂質體學研究（MetaboLights MTBLS4461，365 個脂質，糖尿病）。程式在 `dev/examples/`。

## 文件

- 函數說明：`?secondaryFit` 與 `?secondaryFitSE`。
- Vignette：以 `build_vignettes = TRUE` 安裝後，執行 `vignette("secondaryCC")`。
- [`dev/method_spec.md`](dev/method_spec.md)：實作所依據的方法，逐式對照。
- [`dev/explainer/`](dev/explainer)：繁體中文的圖文解說（HTML；請下載後用瀏覽器開啟）。

延伸閱讀：Ma Y, Carroll RJ (2016), Semiparametric estimation in the secondary analysis of case–control studies, *J R Stat Soc B* 78:127–151；Tchetgen Tchetgen EJ (2014), A general regression framework for a secondary outcome in case–control studies, *Biostatistics* 15:117–128；Prentice RL, Pyke R (1979), Logistic disease incidence models and case–control studies, *Biometrika* 66:403–411。

## 引用

如果你使用 secondaryCC，請引用提出這個方法的論文，並註明套件版本（`packageVersion("secondaryCC")`）：

> Wei J, Carroll RJ, Müller UU, Van Keilegom I, Chatterjee N (2013). Robust estimation for homoscedastic regression in the secondary analysis of case–control data. *Journal of the Royal Statistical Society: Series B* 75(1):185–206. doi:[10.1111/j.1467-9868.2012.01052.x](https://doi.org/10.1111/j.1467-9868.2012.01052.x)

## 授權與回報問題

Artistic License 2.0。bug 與問題請到 [GitHub issues](https://github.com/MartinChiaHsinLiu/secondaryCC/issues) 回報。
