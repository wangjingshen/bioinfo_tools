import os
NUM_THREADS = 20
os.environ["OMP_NUM_THREADS"] = str(NUM_THREADS)
os.environ["OPENBLAS_NUM_THREADS"] = str(NUM_THREADS)
os.environ["MKL_NUM_THREADS"] = str(NUM_THREADS)
os.environ["VECLIB_MAXIMUM_THREADS"] = str(NUM_THREADS)
os.environ["NUMEXPR_NUM_THREADS"] = str(NUM_THREADS)

import argparse
import json
import random
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import safetensors.torch
import torch
from torch import nn
from transformers import AutoModelForCausalLM, AutoTokenizer

# ---------------------- 复现与线程 ----------------------
random.seed(39)
np.random.seed(39)
torch.manual_seed(39)
torch.set_num_threads(NUM_THREADS)
torch.set_num_interop_threads(1)

MODEL_DIR = "/SGRNJ06/randd/USER/wangjingshen/bioinfo_tools/projects/AI/CellGemma/model/cellgemma-e4b"

# ---------------------- 本地加载模型 ----------------------
tokenizer = AutoTokenizer.from_pretrained(MODEL_DIR, local_files_only=True)
model = AutoModelForCausalLM.from_pretrained(
    MODEL_DIR,
    device_map="auto",
    dtype=torch.bfloat16,
    local_files_only=True,
).eval()


def load_hf_json(filename: str):
    filepath = Path(MODEL_DIR) / filename
    with open(filepath, encoding="utf-8") as f:
        return json.load(f)


# ---------------------- ExpressionDecoder ----------------------
class ExpressionDecoder(nn.Module):
    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(name: str):
    cfg = load_hf_json(f"decoders/{name}/config.json")
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    weight_path = Path(MODEL_DIR) / f"decoders/{name}/model.safetensors"
    decoder.load_state_dict(safetensors.torch.load_file(str(weight_path)))
    mean_deltas = load_hf_json(f"decoders/{name}/mean_delta_global.json")
    decoder.eval()
    print(f"[Decoder:{name}] input_dim={cfg['input_dim']}, hidden_dims={cfg['hidden_dims']}")
    return decoder, mean_deltas


# ---------------------- Prompt 构造 ----------------------
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

controls_all = load_hf_json("controls_sample.json")


def load_control_cell(dataset: str, cell_idx: int, mean_deltas: dict):
    """Returns genes, control expression and mean-shift baseline."""
    controls = controls_all[dataset]
    genes = [g.upper() for g in controls["genes"]]
    cell = controls["cells"][cell_idx]
    ctrl_expr = np.asarray(cell["expression"], dtype=np.float32)

    mean_deltas_u = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.asarray([mean_deltas_u.get(g, 0.0) for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)
    return genes, ctrl_expr, baseline, mean_vec


def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(perturbation_text, genes, ctrl_expr, baseline) -> str:
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def format_chat_prompt(prompt: str) -> str:
    if getattr(tokenizer, "chat_template", None):
        try:
            return tokenizer.apply_chat_template(
                [{"role": "user", "content": prompt}],
                tokenize=False,
                add_generation_prompt=True,
            )
        except Exception as e:
            print(f"[Warn] apply_chat_template failed, fallback to manual: {e}")
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def generate(prompt: str, temperature: float = 0.7, max_new_tokens: int = 8192) -> str:
    chat_text = format_chat_prompt(prompt)
    inputs = tokenizer(
        chat_text,
        return_tensors="pt",
        add_special_tokens=False,
    ).to(model.device)

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tokenizer.eos_token_id]
    if eot_id is not None and eot_id != tokenizer.unk_token_id:
        eos_ids.append(eot_id)

    with torch.no_grad():
        outputs = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=True,
            temperature=temperature,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=eos_ids,
        )

    generated = outputs[0, inputs["input_ids"].shape[1]:]
    return tokenizer.decode(generated, skip_special_tokens=True).strip()


# ---------------------- 输出解析与重建 ----------------------
def parse_genes(text: str, gene_to_idx: dict) -> tuple[list[str], list[str]]:
    up, down = [], []
    pattern = re.compile(r"(?<![A-Za-z0-9_])([+-])([A-Za-z0-9_.-]+)")
    for sign, g in pattern.findall(text):
        gu = g.upper()
        if gu in gene_to_idx:
            if sign == "+":
                up.append(gu)
            else:
                down.append(gu)
    return list(dict.fromkeys(up)), list(dict.fromkeys(down))


def build_decoder_features(up, down, baseline, gene_to_idx, input_dim):
    task_oh = [0.0] * 7 + [1.0]  # 8 维任务 one-hot
    feats, ctrl_vals, idxs = [], [], []
    for is_up, g_list in ((1.0, up), (0.0, down)):
        for rank, g in enumerate(g_list):
            idx = gene_to_idx[g]
            feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
            ctrl_vals.append(float(baseline[idx]))
            idxs.append(idx)
    if feats and len(feats[0]) != input_dim:
        raise ValueError(
            f"Decoder feature dim mismatch: constructed {len(feats[0])}, "
            f"decoder expects {input_dim}"
        )
    return feats, ctrl_vals, idxs


def reconstruct(text, genes, ctrl_expr, baseline, decoder):
    """官方语义：predicted_lfc = predicted_expr - ctrl_expr（线性差值）。"""
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, gene_to_idx)
    residual_vec = np.zeros_like(baseline, dtype=np.float32)

    if up or down:
        feats, ctrl_vals, idxs = build_decoder_features(
            up, down, baseline, gene_to_idx, decoder.input_dim
        )
        if feats:
            feats_t = torch.tensor(feats, dtype=torch.float32)
            ctrl_t = torch.tensor(ctrl_vals, dtype=torch.float32)
            with torch.no_grad():
                deltas = decoder(feats_t, ctrl_t).cpu().numpy().flatten()
            for idx, delta in zip(idxs, deltas):
                residual_vec[idx] = float(delta)

    predicted_expr = baseline + residual_vec
    predicted_lfc = predicted_expr - ctrl_expr
    return predicted_expr, predicted_lfc, residual_vec, up, down


# ---------------------- 主流程 ----------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default="k562")
    parser.add_argument("--decoder-name", default="k562")
    parser.add_argument("--target-gene", default="GRAMD1B")
    parser.add_argument("--n-cells", type=int, default=1)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-new-tokens", type=int, default=2048)
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    kg = load_hf_json("kg_sentences.json")
    target = args.target_gene.upper()
    target_kg = kg.get(target)
    if target_kg is None:
        target_kg = f"{target} is a protein-coding gene."
        print(f"[Warn] {target} not in kg_sentences.json, fallback.")
    perturb = f"Gene knockdown: {target_kg.strip()}"

    decoder, mean_deltas = load_decoder(args.decoder_name)

    avail_cells = len(controls_all[args.dataset]["cells"])
    n_cells = min(args.n_cells, avail_cells)
    if n_cells <= 0:
        raise ValueError("n_cells must be > 0")

    genes, ctrl_expr0, baseline0, mean_vec = load_control_cell(args.dataset, 0, mean_deltas)
    print(f"[Check] n_genes={len(genes)}, unique={len(set(genes))}")
    print(f"[Check] ctrl_expr range: [{ctrl_expr0.min():.4g}, {ctrl_expr0.max():.4g}], mean={ctrl_expr0.mean():.4g}")
    print(f"[Check] mean_vec range: [{mean_vec.min():.4g}, {mean_vec.max():.4g}], mean={mean_vec.mean():.4g}")
    if len(genes) != len(set(genes)):
        raise ValueError("genes 列表存在重复，请先去重。")

    n_genes = len(genes)
    pred_expr_mat = np.zeros((n_cells, n_genes), dtype=np.float32)
    ctrl_expr_mat = np.zeros((n_cells, n_genes), dtype=np.float32)
    baseline_mat = np.zeros((n_cells, n_genes), dtype=np.float32)
    lfc_mat = np.zeros((n_cells, n_genes), dtype=np.float32)        # 官方 predicted_lfc
    residual_mat = np.zeros((n_cells, n_genes), dtype=np.float32)   # 模型预测残差

    llm_text_list, up_counts, down_counts = [], [], []

    for cid in range(n_cells):
        print(f"[Run] Processing cell {cid}/{n_cells - 1}")
        g, ctrl_expr, baseline, _ = load_control_cell(args.dataset, cid, mean_deltas)

        if g != genes:
            missing = [x for x in genes if x not in set(g)]
            if missing:
                raise ValueError(f"Cell {cid} gene mismatch, missing: {missing[:5]}")

        prompt = build_prompt(perturb, g, ctrl_expr, baseline)
        text_out = generate(prompt, temperature=args.temperature, max_new_tokens=args.max_new_tokens)

        if cid == 0:
            print("[Debug] First LLM output preview:")
            print(text_out[:500])

        pred_expr, pred_lfc, residual, up, down = reconstruct(
            text_out, g, ctrl_expr, baseline, decoder
        )

        pred_expr_mat[cid, :] = pred_expr
        ctrl_expr_mat[cid, :] = ctrl_expr
        baseline_mat[cid, :] = baseline
        lfc_mat[cid, :] = pred_lfc
        residual_mat[cid, :] = residual

        llm_text_list.append(text_out)
        up_counts.append(len(up))
        down_counts.append(len(down))
        print(f"[Cell {cid}] parsed up={len(up)}, down={len(down)}")

    # ---------- 汇总：只用官方语义的线性 lfc ----------
    mean_lfc = np.mean(lfc_mat, axis=0)
    mean_residual = np.mean(residual_mat, axis=0)

    df_summary = pd.DataFrame({
        "gene": genes,
        "mean_lfc": mean_lfc,
        "mean_residual": mean_residual,
    })

    # GSEA rank：用 mean_lfc（官方 pred - ctrl）
    df_rank = df_summary[["gene", "mean_lfc"]].copy()
    df_rank.to_csv(
        out_dir / f"{target.lower()}_kd_{args.dataset}_gsea.rnk",
        sep="\t", index=False, header=False,
    )
    df_summary.to_csv(
        out_dir / f"{target.lower()}_kd_{args.dataset}_mean_lfc.csv",
        index=False,
    )

    df_llm = pd.DataFrame({
        "cell_id": range(n_cells),
        "llm_out": llm_text_list,
        "n_up": up_counts,
        "n_down": down_counts,
    })
    df_llm.to_csv(out_dir / "llm_outputs.csv", index=False)

    adata = ad.AnnData(
        X=pred_expr_mat,
        obs=pd.DataFrame(index=[f"cell_{i}" for i in range(n_cells)]),
        var=pd.DataFrame(index=genes),
    )
    adata.var["gene"] = genes
    adata.layers["control_expr"] = ctrl_expr_mat
    adata.layers["baseline"] = baseline_mat
    adata.layers["lfc"] = lfc_mat            # 官方 pred - ctrl
    adata.layers["residual"] = residual_mat
    adata.write_h5ad(out_dir / f"{target.lower()}_kd_{args.dataset}_multi_cell.h5ad")

    if target in genes:
        ti = genes.index(target)
        print(
            f"[Target {target}] ctrl={ctrl_expr_mat[:, ti].mean():.4g}, "
            f"baseline={baseline_mat[:, ti].mean():.4g}, "
            f"residual={residual_mat[:, ti].mean():.4g}, "
            f"pred={pred_expr_mat[:, ti].mean():.4g}, "
            f"mean_lfc={mean_lfc[ti]:.4g}"
        )

    print("Done.")


if __name__ == "__main__":
    main()