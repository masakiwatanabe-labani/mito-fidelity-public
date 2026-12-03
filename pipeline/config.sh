# 統一パイプラインの設定（版を固定）。すべてのスクリプトがこれを読む。
ROOT=/Users/lab-ani/mito_fidelity
SALMON=$ROOT/env/salmon/bin/salmon            # salmon 2.12.0（bioconda、env/README.md）
SRATOOLS=$ROOT/env/sratools/bin               # sra-tools 3.4.1（fasterq-dump、vdb-validate）
SRA_BASE=https://sra-pub-run-odp.s3.amazonaws.com/sra   # NCBI SRA の公開ミラー（AWS Open Data）。ENA の fastq は転送が遅い（0.4 MB/s）ので使わない
GENCODE_RELEASE=M39                            # マウス: GENCODE M39（GRCm39）
GENCODE_BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${GENCODE_RELEASE}
REF=$ROOT/pipeline/ref/gencode_${GENCODE_RELEASE}
INDEX=$REF/salmon_index_k31_decoy
KMER=31
SALMON_QUANT_OPTS="-l A --validateMappings --gcBias --seqBias"   # 全データセット共通
KEEP_FASTQ=0                                   # 0: 定量後に FASTQ を消す（.sra は pipeline/sra/ に残す）
