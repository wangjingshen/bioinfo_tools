# dl.py
from huggingface_hub import snapshot_download

snapshot_download(
    repo_id="google/cellgemma-e4b",
    local_dir="./cellgemma-e4b",
    local_dir_use_symlinks=False
)