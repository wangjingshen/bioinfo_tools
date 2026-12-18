conda env create --prefix /SGRNJ/Public/Software/conda_env/cellgemma_env -f environment.yml

source activate /SGRNJ/Public/Software/conda_env/cellgemma_env

pip install -U torch
pip install -U "huggingface_hub[cli]"
pip install -U huggingface_hub
pip install anndata