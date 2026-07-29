# PK ODE Simulation Lab with mrgsolve and Shiny

単回経口投与後の濃度–時間曲線、`dC/dt`、吸収・消失・分布速度、累積消失量、質量収支を
対話的に確認する教育用Shinyアプリです。

4つのPKモデルを別々のmrgsolve C++ファイルとして実装しています。単一被験者、IIVなし、
残差誤差なし、投与時刻0 hのMVPです。状態変数はすべてamount（mg）で管理します。

## 現在の環境確認

- R 4.6.0
- ggplot2 4.0.3
- mrgsolve 2.0.1
- shiny 1.14.0
- testthat: 未インストール

このプロジェクトはパッケージを自動インストールしません。4モデルのコンパイル、デフォルト
シミュレーション、クリーンなRscriptからのShiny起動は確認済みです。testthatは未導入のため、
testthatによるテストスイート実行のみ未確認です。

## 必要パッケージ

アプリ実行：

- mrgsolve
- shiny
- ggplot2

テスト：

- testthat

利用者が明示的にインストールする場合の例です。このコマンドをアプリが自動実行することはありません。

```r
install.packages(c("mrgsolve", "shiny", "ggplot2", "testthat"))
```

Windowsでmrgsolveモデルをコンパイルするには、使用するRバージョンと互換性のあるRtoolsも必要です。
このホストにはRtools 4.5が既に存在するため、`config/Makevars.win` を条件付きで使用します。
該当コンパイラがない環境ではこのファイルは選択されず、通常のRツールチェーン設定を使います。

## 起動方法

必要パッケージを準備した後、クリーンなRセッションから実行します。

```r
shiny::runApp("C:/Users/takeu/OneDrive/Github/poppk_demo/pk_shiny_mrgsolve")
```

またはPowerShellから：

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" -e `
  "shiny::runApp('C:/Users/takeu/OneDrive/Github/poppk_demo/pk_shiny_mrgsolve', launch.browser = TRUE)"
```

アプリ起動時に4モデルを一度だけ`mread_cache()`でコンパイルします。Dose、F、PKパラメータ、
end time、deltaを変更しても再コンパイルしません。シミュレーションはSimulateボタンを押した
ときだけ実行されます。

## 複数シナリオの比較

1. モデル、Dose、F、PKパラメータを設定します。
2. 必要に応じて`Scenario label`を入力し、`Simulate / Add`を押します。
3. 条件を変更して繰り返すと、比較セットへシナリオが追加されます。
4. 同じScenario labelを指定すると、そのシナリオを新しい条件で更新します。
5. `Clear comparison`で比較セットを空にできます。`Reset`はアプリ全体を初期化します。

Concentration、semi-log、dC/dtはシナリオをoverlay表示します。Rate decompositionは、
amount rateとconcentration rateを分けたまま、寄与成分ごとのfacet内でシナリオをoverlay
します。Summaryの比較表には以下を表示します。

- モデル、Dose、F、モデル固有パラメータ
- Cmax、Tmax、AUC0-t、終了時濃度
- 最初に追加したシナリオを基準とするCmaxおよびAUCの変化率
- 基準シナリオからのTmax差
- 最大質量収支誤差

`Download comparison CSV`は、全シナリオの時系列データをScenario列およびModel列付きで
保存します。比較セットに追加したシナリオのend timeやoutput intervalは個別に保持されます。

## モデル

### Model 1: 1-compartment、一次吸収、線形消失

```text
CP = ACENT / V
RABS = KA * AGUT
RELIM = CL * CP

dAGUT/dt  = -RABS
dACENT/dt = RABS - RELIM
dAELIM/dt = RELIM
dCP/dt    = (RABS - RELIM) / V
```

パラメータ：KA (1/h)、CL (L/h)、V (L)

### Model 2: 2-compartment、一次吸収、線形消失

```text
CP = ACENT / VC
CPP = APERI / VP
RABS = KA * AGUT
RELIM = CL * CP
R_C_TO_P = Q * CP
R_P_TO_C = Q * CPP

dAGUT/dt  = -RABS
dACENT/dt = RABS - RELIM - R_C_TO_P + R_P_TO_C
dAPERI/dt = R_C_TO_P - R_P_TO_C
dAELIM/dt = RELIM
dCP/dt    = (RABS - RELIM - R_C_TO_P + R_P_TO_C) / VC
```

パラメータ：KA (1/h)、CL (L/h)、VC (L)、Q (L/h)、VP (L)

### Model 3: 1-compartment、一次吸収、Michaelis–Menten消失

```text
CP = ACENT / V
RABS = KA * AGUT
RELIM = VMAX * CP / (KM + CP)

dAGUT/dt  = -RABS
dACENT/dt = RABS - RELIM
dAELIM/dt = RELIM
dCP/dt    = (RABS - RELIM) / V
```

パラメータ：KA (1/h)、V (L)、VMAX (mg/h)、KM (mg/L)

低濃度では`RELIM ≈ (VMAX/KM) × CP`、高濃度では`RELIM → VMAX`です。

### Model 4: 1-compartment、飽和吸収、線形消失

```text
CP = ACENT / V
RABS = VMAXA * AGUT / (KMA + AGUT)
RELIM = CL * CP

dAGUT/dt  = -RABS
dACENT/dt = RABS - RELIM
dAELIM/dt = RELIM
dCP/dt    = (RABS - RELIM) / V
```

パラメータ：VMAXA (mg/h)、KMA (mg)、CL (L/h)、V (L)

低いdepot amountでは`RABS ≈ (VMAXA/KMA) × AGUT`、高いdepot amountでは
`RABS → VMAXA`です。

## 投与、単位、質量収支

- depotへの投入量：`Dose × F` mg
- time：h
- amount：mg
- volume：L
- concentration：mg/L
- physical rate：mg/h
- concentration derivative：mg/L/h

各モデルに`AELIM`を状態変数として追加し、

```text
mass-balance error =
Dose × F - (AGUT + ACENT + APERI + AELIM)
```

を各時点で計算します。1Cモデルでは`APERI = 0`です。

## Rate decomposition

物理速度と濃度速度を同じ軸に重ねません。

- amount contribution：mg/h
- concentration contribution：amount contributionをVまたはVCで割ったmg/L/h
- 吸収とperipheral-to-centralは正
- 消失とcentral-to-peripheralは負
- signed concentration contributionsの合計が`DCDT`になります

## 入力検証

以下を拒否します。

- Dose <= 0
- F <= 0またはF > 1
- KA、CL、V、VC、VP、VMAX、KM、VMAXA、KMA <= 0
- Q < 0
- end time <= 0
- delta <= 0
- delta >= end time
- 必須値の欠測、非数値、非有限値

semi-log plotは元データを変更せず、CP <= 0または非有限の行だけを描画対象から除き、
除外数を画面に表示します。

## テスト

必要パッケージを準備後、アプリフォルダをworking directoryとして実行します。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" tests/testthat.R
```

テスト内容：

1. 1C線形モデルとBateman解析解
2. captureしたdC/dtと中心差分
3. F=1の質量収支
4. 全モデルのamount・濃度の非負性
5. MM消失の低濃度線形近似
6. 高濃度でのRELIM/VMAX
7. 低AGUTでの一次吸収近似
8. 高AGUTでのRABS/VMAXA
9. 不正入力の拒否
10. 全モデルのデフォルト実行

dC/dt比較では、投与イベント直後と両端を除外します。

## ファイルの責務

- `models/*.cpp`: ODE、状態変数、capture
- `R/load_models.R`: 起動時コンパイルとモデル保持
- `R/model_definitions.R`: UI、式、parameter metadata
- `R/input_validation.R`: 入力検証
- `R/run_simulation.R`: parameter更新、投与イベント、mrgsolve実行、速度分解、質量収支
- `R/calculate_metrics.R`: Cmax、Tmax、AUC、終了時指標
- `R/scenario_comparison.R`: 複数条件の結合、比較指標、基準シナリオからの変化量
- `R/plot_*.R`: 単位別の描画
- `R/format_results.R`: 表・式表示・共通テーマ
- `app.R`: UIとreactive orchestrationのみ
