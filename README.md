# popPK nlmixr2 educational demo

R、rxode2、nlmixr2 を用いた母集団薬物動態解析の教育用プロジェクトです。Phase 1
（環境確認、試験デザイン・共変量生成、2-compartment PKシミュレーション、解析データ作成、
EDA）とPhase 2（構造モデル、残差誤差、IIV構造の比較）を実装しています。

## Phase 1の実行

プロジェクトルートで、クリーンなRセッションから次を実行します。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/run_phase1.R
```

個別に実行する場合の順番は次のとおりです。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/00_check_environment.R
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/01_simulate_covariates.R
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/02_simulate_pk_data.R
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/03_prepare_analysis_data.R
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/04_eda.R
```

別の環境で `Rscript` がPATHにある場合は、実行ファイルの絶対パスを `Rscript` に置き換えられます。
不足パッケージは自動インストールしません。`R/00_check_environment.R` が不足を報告します。

このWindows環境ではRtools 4.5が既に導入されていますが、rxode2のモデルコンパイル用サブプロセスから
`gcc` が見えない設定でした。`config/Makevars.win` は既存のコンパイラを明示するローカルフォールバックです。
該当するRtoolsがない環境では、このファイルは自動適用されません。

## シミュレーション設計

- 被験者180例、単回経口投与
- 50、100、200 mgを各60例
- 各用量内でfasted/fedを各30例
- CYPは各用量内でEM 36例、IM 18例、PM 6例（全体で60/30/10%）
- rich 60例（9点）、sparse 120例（5点）
- rich採血 nominal time: 0.25、0.5、1、2、4、8、12、24、48 h（小さな時刻ずれあり）
- sparse採血 window: 0.25-1、1-3、4-8、12-24、36-48 hから各1点
- 2-compartment、一次吸収、一次消失、combined residual error
- 乱数seedは `config/simulation_config.yml` に固定

真の典型パラメータ、IIV、残差誤差、共変量効果は
`config/simulation_truth.yml` に分離しています。個人別真値は
`data/simulation/subject_truth.csv` に出力されますが、解析データ作成とEDAはこれらの真値ファイルを
読みません。後続Phaseのparameter recoveryでのみ利用する設計です。

## 主な出力

- `data/raw/simulated_pk_data.csv`: 正常なシミュレーションデータ
- `data/derived/analysis_dataset.csv`: BLQをM1（DV欠測、MDV=1）として扱う解析データ
- `data/derived/data_dictionary.csv`: 変数・単位・定義
- `data/qc/simulated_pk_data_with_qc_issues.csv`: 故意の問題を含むQC教材
- `data/qc/qc_issue_manifest.csv`: 故意に入れた問題の正解一覧
- `output/tables/`: デザイン、共変量、濃度、BLQ、EDA signalの集計
- `output/figures/eda/`: 17個のPNGとmultipage PDF
- `output/logs/`: スクリプト別ログ
- `session_info.txt`: Rとパッケージのセッション情報

## 解析データの主な単位と規約

| 変数 | 単位・規約 |
|---|---|
| TIME, TAD | hour |
| AMT, DOSE | mg |
| DV, DV_RAW, LLOQ | mg/L |
| WT | kg |
| eGFR | mL/min/1.73m2 |
| EVID | 1: dosing、0: observation |
| CMT | 1: depot、2: central observation |
| MDV | 1: DVをモデルに使用しない、0: 使用 |
| BLQ | 1: DV_RAW < LLOQ |

`DV_RAW` は生成された正の濃度を保持します。`DV` は主解析用で、BLQ観測では欠測です。
Phase 1ではモデル推定を行わないため、このBLQ規約はデータ準備の明示的な初期方針です。

## Phase 2: nlmixr2モデル比較

Phase 2はFOCEIを使用し、全モデルで同じ解析データ、推定法、診断出力を使用します。
1C/2Cおよび各残差・IIV候補は`models/`内の別ファイルです。

### 候補モデル

| 検討段階 | 候補 |
|---|---|
| 構造 | 1C combined IIV(CL,V,KA)、2C combined IIV(CL,Vc,KA) |
| 2C残差誤差 | additive、proportional、combined2 |
| 2C IIV | CL、CL+Vc、CL+Vc+KA、CL–Vc相関+KA |

比較表には候補が9行ありますが、2C combined＋IIV(CL,Vc,KA)を構造・残差・IIV比較で
再利用するため、固有の推定は7本です。

### 実行モード

まず30例のdebugを実行します。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/run_phase2.R --debug
```

180例全体を反復数制限付きで実行する場合は`--bounded`を指定します。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/run_phase2.R --bounded
```

`--bounded`はFOCEIのouter iterationを20、outer evaluationを60、inner iterationを150、
retryを0に制限します。共分散ステップとCWRESは実行します。これは計算時間を制限するための
実行モードで、最終OFVが最小点でない、gradient warningが残るなどの場合は確定モデルとして
扱わないでください。

制限なしの通常設定を実行する場合はフラグを付けません。既存RDSは再利用されます。
再推定する場合のみ`--force`を追加します。

```powershell
& "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" R/run_phase2.R
```

個別実行順は次のとおりです。

1. `R/05_fit_1c_base.R`
2. `R/06_fit_2c_base.R`
3. `R/07_compare_structural_models.R`
4. `R/08_evaluate_residual_iiv_models.R`
5. `R/09_compile_phase2_comparison.R`

各スクリプトにも`--debug`、`--bounded`、`--force`を指定できます。

### Phase 2の診断

- OFV、AIC、BIC、delta OFV
- 固定効果推定値、SE、RSE、95% CI
- omega、eta shrinkage
- covariance method、condition number、最大パラメータ相関
- gradient issueとnlmixr2 runInfo
- DV vs PRED、DV vs IPRED
- CWRES（利用できない場合IWRES）vs TIME/PRED
- 用量・FOOD別残差
- 代表被験者のDV/PRED/IPRED個体別フィット
- PRED/IPRED RMSE、残差中央値、|CWRES|>2率

OFVのみで自動採択しません。RSE、shrinkage、個体別fit、残差の時間・予測値依存性、
共分散・gradient警告、条件数、パラメータ相関を合わせて評価します。明示ODEモデルの
FOCEI経路では、この環境でLSODAの`intdy`エラーが公式データでも再現したため、線形
1C/2Cの同じ数式を解析的に解くnlmixr2 5.0の`linCmt()`を使用しています。

### 現在の実行状況

- 30例debug：固有7モデルすべて完了
- 180例bounded：1C base、2C base、2C additive、2C proportionalを完了
- 180例bounded未実行：2C IIV(CL)、2C IIV(CL+Vc)、2C correlated IIV(CL,Vc)+KA
- 制限なしfull fit：長時間となるため未完了

途中停止したfitのRDSは作成されません。再開時には既存の完了RDSを再利用し、未完了候補から
処理されます。

## Phase 2以降の範囲外

次は未実装です。

- 共変量モデル、base/final model
- GOF、VPC、parameter recovery
- 最終Quartoレポート

## mrgsolve Shiny教育アプリ

単回経口投与の4種類のPKモデルについて、濃度、dC/dt、速度分解、質量収支を確認する
独立したShinyアプリを `pk_shiny_mrgsolve/` に収録しています。必要パッケージと起動方法は
`pk_shiny_mrgsolve/README.md` を参照してください。このアプリはnlmixr2推定ワークフローとは
独立しており、パッケージを自動インストールしません。
