#!/usr/bin/env python3
"""Train a GPU neural residual over a linear-growth density baseline."""

import json
import os
from pathlib import Path
import time

import matplotlib.pyplot as plt
import numpy as np
import torch
from torch import nn
import torch.nn.functional as functional


HERE = Path(__file__).resolve().parent
DATA = np.load(HERE / "flamingo_cdm_96.npz")
DENSITY = torch.from_numpy(DATA["density"].astype(np.float32))
SCALE_FACTORS = torch.from_numpy(DATA["scale_factors"].astype(np.float32))
REDSHIFTS = DATA["redshifts"]
TRAIN_PAIRS = ((0, 1), (1, 2), (2, 3), (4, 5))
VALIDATION_PAIR = (3, 4)
EPSILON = 1.0e-3
PATCH = 32
STEPS = 500
BATCH = 6


class ResidualCNN(nn.Module):
    def __init__(self, width=20):
        super().__init__()
        self.layers = nn.Sequential(
            nn.Conv3d(2, width, 3, padding=1, padding_mode="circular"),
            nn.GELU(),
            nn.Conv3d(width, width, 3, padding=1, padding_mode="circular"),
            nn.GELU(),
            nn.Conv3d(width, width, 3, padding=1, padding_mode="circular"),
            nn.GELU(),
            nn.Conv3d(width, 1, 3, padding=1, padding_mode="circular"),
        )
        nn.init.zeros_(self.layers[-1].weight)
        nn.init.zeros_(self.layers[-1].bias)

    def forward(self, baseline_log_density, growth_ratio):
        ratio_channel = torch.full_like(baseline_log_density, growth_ratio)
        correction = self.layers(torch.cat((baseline_log_density, ratio_channel), dim=1))
        return baseline_log_density + correction


def linear_growth_baseline(density, ratio):
    contrast = ratio * (density - 1.0)
    density_out = torch.clamp(1.0 + contrast, min=EPSILON)
    density_out = density_out / density_out.mean(dim=(-3, -2, -1), keepdim=True)
    return density_out


def random_periodic_patch(volume, starts):
    indices = [torch.arange(start, start + PATCH) % volume.shape[-1] for start in starts]
    return volume[indices[0]][:, indices[1]][:, :, indices[2]]


def make_batch(device, generator):
    baselines, targets, ratios = [], [], []
    for _ in range(BATCH):
        pair = TRAIN_PAIRS[int(torch.randint(len(TRAIN_PAIRS), (), generator=generator))]
        starts = [int(torch.randint(DENSITY.shape[-1], (), generator=generator)) for _ in range(3)]
        current = random_periodic_patch(DENSITY[pair[0]], starts)
        target = random_periodic_patch(DENSITY[pair[1]], starts)
        ratio = float(SCALE_FACTORS[pair[1]] / SCALE_FACTORS[pair[0]])
        baseline = linear_growth_baseline(current[None, None], ratio)[0]
        baselines.append(baseline)
        targets.append(target[None])
        ratios.append(ratio)
    return (
        torch.stack(baselines).to(device),
        torch.stack(targets).to(device),
        ratios,
    )


def spectral_loss(prediction, target):
    pred_fft = torch.fft.rfftn(prediction - 1.0, dim=(-3, -2, -1))
    target_fft = torch.fft.rfftn(target - 1.0, dim=(-3, -2, -1))
    pred_power = pred_fft.abs().square().mean(dim=0)
    target_power = target_fft.abs().square().mean(dim=0)
    return functional.mse_loss(torch.log1p(pred_power), torch.log1p(target_power))


def predict(model, current, ratio, device):
    current = current[None, None].to(device)
    baseline = linear_growth_baseline(current, ratio)
    baseline_log = torch.log(baseline + EPSILON)
    with torch.no_grad():
        pred_log = model(baseline_log, ratio)
        raw_density = torch.exp(pred_log)
        prediction = raw_density / raw_density.mean(dim=(-3, -2, -1), keepdim=True)
    return baseline[0, 0].cpu().numpy(), prediction[0, 0].cpu().numpy()


def correlation(left, right):
    left = left.ravel() - left.mean()
    right = right.ravel() - right.mean()
    return float(np.dot(left, right) / np.sqrt(np.dot(left, left) * np.dot(right, right)))


def radial_power(field, bins=24):
    n = field.shape[0]
    fft = np.fft.rfftn(field - field.mean())
    power = np.abs(fft) ** 2
    kx = np.fft.fftfreq(n)[:, None, None]
    ky = np.fft.fftfreq(n)[None, :, None]
    kz = np.fft.rfftfreq(n)[None, None, :]
    kmag = np.sqrt(kx * kx + ky * ky + kz * kz)
    edges = np.linspace(0.0, kmag.max(), bins + 1)
    which = np.digitize(kmag.ravel(), edges) - 1
    spectrum = np.array(
        [power.ravel()[which == i].mean() if np.any(which == i) else np.nan for i in range(bins)]
    )
    return 0.5 * (edges[1:] + edges[:-1]), spectrum


def main():
    torch.manual_seed(7)
    np.random.seed(7)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type != "cuda":
        raise RuntimeError("CUDA GPU is required for this experiment")
    model = ResidualCNN().to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=2.0e-3, weight_decay=1.0e-5)
    generator = torch.Generator().manual_seed(11)
    history = []
    start_time = time.time()

    model.train()
    for step in range(1, STEPS + 1):
        baselines, targets, ratios = make_batch(device, generator)
        baseline_log = torch.log(baselines + EPSILON)
        predictions = []
        raw_means = []
        for item, ratio in zip(baseline_log, ratios):
            pred_log = model(item[None], ratio)
            raw = torch.exp(pred_log)
            raw_means.append(raw.mean())
            predictions.append(raw / raw.mean(dim=(-3, -2, -1), keepdim=True))
        prediction = torch.cat(predictions, dim=0)
        log_loss = functional.mse_loss(torch.log(prediction + EPSILON), torch.log(targets + EPSILON))
        field_loss = functional.l1_loss(prediction, targets)
        mass_loss = torch.stack([(mean - 1.0).square() for mean in raw_means]).mean()
        fft_loss = spectral_loss(prediction, targets)
        loss = log_loss + 0.25 * field_loss + 0.05 * mass_loss + 0.005 * fft_loss
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        history.append(float(loss.detach()))
        if step == 1 or step % 50 == 0:
            print(f"step={step:04d} loss={history[-1]:.6f}")

    elapsed = time.time() - start_time
    model.eval()
    source, target_index = VALIDATION_PAIR
    ratio = float(SCALE_FACTORS[target_index] / SCALE_FACTORS[source])
    target = DENSITY[target_index].numpy()
    baseline, prediction = predict(model, DENSITY[source], ratio, device)
    corr_baseline = correlation(baseline, target)
    corr_prediction = correlation(prediction, target)
    k, p_target = radial_power(target)
    _, p_baseline = radial_power(baseline)
    _, p_prediction = radial_power(prediction)
    valid = np.isfinite(p_target) & (p_target > 0) & (k > 0)
    power_error_baseline = float(np.median(np.abs(p_baseline[valid] / p_target[valid] - 1.0)))
    power_error_prediction = float(np.median(np.abs(p_prediction[valid] / p_target[valid] - 1.0)))

    torch.save(
        {"model": model.state_dict(), "grid": 96, "validation_pair": VALIDATION_PAIR},
        HERE / "surrogate_checkpoint.pt",
    )
    metrics = {
        "device": torch.cuda.get_device_name(0),
        "steps": STEPS,
        "training_seconds": elapsed,
        "train_pairs_redshift": [[float(REDSHIFTS[a]), float(REDSHIFTS[b])] for a, b in TRAIN_PAIRS],
        "validation_pair_redshift": [float(REDSHIFTS[source]), float(REDSHIFTS[target_index])],
        "correlation_baseline": corr_baseline,
        "correlation_neural": corr_prediction,
        "median_power_relative_error_baseline": power_error_baseline,
        "median_power_relative_error_neural": power_error_prediction,
    }
    (HERE / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")

    centre = target.shape[2] // 2
    figure, axes = plt.subplots(1, 4, figsize=(16, 4.2), constrained_layout=True)
    panels = (
        (baseline[:, :, centre], "Linear-growth baseline"),
        (prediction[:, :, centre], "Neural residual"),
        (target[:, :, centre], "SWIFT target"),
        (prediction[:, :, centre] - target[:, :, centre], "Residual"),
    )
    for axis, (panel, title) in zip(axes, panels):
        if title == "Residual":
            image = axis.imshow(panel.T, origin="lower", cmap="coolwarm", vmin=-2, vmax=2)
        else:
            image = axis.imshow(np.log10(panel.T + 0.03), origin="lower", cmap="magma", vmin=-1.5, vmax=1.3)
        axis.set_title(title)
        axis.set_xticks([])
        axis.set_yticks([])
        figure.colorbar(image, ax=axis, shrink=0.78)
    figure.suptitle("Held-out transition: z=1 to z=0.5")
    figure.savefig(HERE / "validation_z1_to_z0p5.png", dpi=180)
    plt.close(figure)

    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    os.environ.setdefault("MPLCONFIGDIR", str(HERE / ".mpl-cache"))
    main()
