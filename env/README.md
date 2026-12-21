# 環境の記録

2026-12-02。Mac（arm64、18 コア、64 GB）、macOS の Command Line Tools の clang。

| 追加したもの | 版 | 場所 |
|---|---|---|
| Python 仮想環境（システムの Python 3.9.6 から） | | `env/venv/` |
| numpy | 2.0.2 | venv |
| scipy | 1.13.1 | venv |
| PyYAML | 6.0.3 | venv |
| numpyro | 0.19.0 | venv |
| jax / jaxlib | 0.4.30 | venv |
| cmdstanpy | 1.3.2 | venv |
| CmdStan | 2.40.0 | `env/cmdstan/cmdstan-2.40.0/`（ソースからビルド） |
| pandas | 2.3.3 | venv（Dataset EV の読み込み、要約） |
| xlrd | 2.0.2 | venv（GSE217928 の xls） |
| matplotlib | 3.9.4 | venv（シミュレーションの図） |
| python-docx（lxml 6.2.1 が一緒に入る） | 1.2.0 | venv（表1・表2 の Word 版。2026-12-05 に追加） |
| pillow | 11.3.0 | venv（matplotlib と一緒に入っていたもの。色覚のシミュレーション `figures/cvd_sim.py` で使う） |
| micromamba | 2.10.0 | `env/micromamba_bin/`（パッケージの置き場は `env/mamba_root/`） |
| salmon | 2.12.0 | `env/salmon/`（micromamba の環境。全パッケージは `env/salmon.packages.txt`） |
| fastp | 1.4.0 | `env/fastp/`（micromamba の環境、conda-forge・bioconda。全パッケージは `env/fastp.packages.txt`、導入の記録は `env/fastp.install.log`）。アダプターとポリ A の除去に使う（2026-12-03 に追加） |
| sra-tools（vdb-validate、fasterq-dump） | 3.4.1 | `env/sratools/`（同。`env/sratools.packages.txt`） |
| pigz | 2.8 | `env/sratools/` |

- 全パッケージの版は `env/requirements.lock.txt`（pip freeze）。
- `env/stan_install.log` は CmdStan の導入と試験モデルの記録。`env/stan_test.stan` は試験用。
- R は 4.6.1 があるが、GEOquery、limma、edgeR、DESeq2、rstan、cmdstanr はどれも入っていない。Phase 3 で差次的発現に R を使うなら追加が要る。
- 台帳づくりのスクリプト（`scripts/`）はシステムの Python と標準ライブラリだけで動く。
- 参照配列は GENCODE M39（GRCm39）。場所と作り方は `pipeline/README.md` と `pipeline/00_reference.sh`。
- **作業ディレクトリの外にできたファイルが 1 つある**：`~/.ncbi/user-settings.mkfg`（sra-tools が初回の実行で自動で作る設定ファイル）。

## R のパッケージ（Phase 3、2026-12-04）

R 4.6.1（/usr/local/bin/R）。パッケージは `env/Rlib/` に入れた（`R_LIBS_USER=env/Rlib`）。Bioconductor 3.24：limma 4.0.0、edgeR 5.0.0、affy 1.92.0、mouse4302cdf 2.18.0、BiocManager 1.30.27。記録は `env/Rlib.install.log`。

## Phase 4 の準備（2026-12-04）

Bioconductor 3.24：hgu133plus2.db 3.13.0、hgu133a.db 3.13.0、org.Hs.eg.db 3.24.6、AnnotationDbi 1.76.1（ヒトのアレイのプローブ → 遺伝子記号。記録は `env/Rlib.install_p4.log`）。GPL13607（Agilent 8x60K）の注釈は GEO のプラットフォームの表（`meta/platforms/GPL13607.full.txt`、2026-12-04 取得。git には入れない）。

## 公開用の写しを作る道具（2026-12-09、指示書 第 17 版）

git-filter-repo 2.47.0（`env/filterrepo/`。システムの Python 3.9.6 から作った別の仮想環境に pip で入れた。追跡していない）。公開用の複製（`~/mito_fidelity_public/`）の中でだけ使い、このリポジトリの履歴には使っていない。

## 事後解析の項目 12 のために追加したもの（2026-12-21、指示書 第 25 版）

Bioconductor 3.24：hgu133plus2cdf 2.18.0（Affymetrix の標準の CDF。`env/Rlib/` に追加）。あわせて使った既存のパッケージ：affy 1.92.0、affyio 1.84.0、preprocessCore 1.76.0、limma 4.0.0、hgu133plus2.db 3.13.0（R 4.6.1）。CEL の読み込みは `affyio::read.celfile`、RMA は `affy::justRMA`。生データ（GEO の RAW の保存ファイル 7 つ、CEL 158 本、1.6 GB）は `analysis/posthoc/12_raw/` に置き、git には入れない（一覧と md5 は `analysis/posthoc/12a_files.tsv`）。
