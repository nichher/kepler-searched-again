export ROCM_PATH=$HOME/rocm-test/install PATH=$HOME/rocm-test/install/bin:$PATH
export KR_PASSES=6 KR_GPU_SLOTS=1 KR_SES_PEAKS=30 KR_GPU_BATCH=${KR_GPU_BATCH:-16384} CMB_FLIP_EXTRA="" LC_ALL=C
WK=$HOME/rocm-test/work; mkdir -p $WK
norm(){ awk '$1=="status"||$1=="check"||$1=="star"||$1=="redacted"{next} $1=="fold"{$NF=""} {print}' "$1" | sha256sum | cut -c1-16; }
