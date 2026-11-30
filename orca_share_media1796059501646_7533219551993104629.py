#!/usr/bin/env python3
"""
DWT-SVD non-blind image watermarking based on:
"Hybrid Non-Blind Watermarking Based on DWT and SVD".

This is watermarking (not encryption). Extraction is non-blind: the original
cover image is required. The watermark is a binary grayscale image.

Install:
    pip install numpy pillow PyWavelets

Examples:
    python dwt_svd.py embed --cover cover.png --watermark watermark.png \
        --output watermarked.png --alpha 23 --key dwt_svd_key.npz

    python dwt_svd.py extract --cover cover.png --watermarked watermarked.png \
        --key dwt_svd_key.npz --output extracted.png --threshold 0.5
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pywt
from PIL import Image


def load_gray(path: str | Path) -> np.ndarray:
    """Load image as float64 grayscale array in range [0, 1]."""
    return np.asarray(Image.open(path).convert("L"), dtype=np.float64) / 255.0


def save_gray(path: str | Path, image: np.ndarray) -> None:
    """Save an array as an 8-bit grayscale PNG/image."""
    arr = np.clip(np.rint(image * 255.0), 0, 255).astype(np.uint8)
    Image.fromarray(arr, mode="L").save(path)


def dwt_ll(image: np.ndarray, wavelet: str = "haar"):
    """Single-level 2-D DWT; return LL and the details tuple."""
    return pywt.dwt2(image, wavelet)


def embed(
    cover_path: str | Path,
    watermark_path: str | Path,
    output_path: str | Path,
    key_path: str | Path,
    alpha: float = 0.08,
    wavelet: str = "haar",
) -> dict[str, float]:
    """
    Embed binary watermark into the LL subband using SVD.

    Arrays are normalized to [0,1], so alpha is in normalized intensity
    units. For example alpha=0.08 corresponds to about 20.4 gray levels.
    """
    cover = load_gray(cover_path)
    watermark = load_gray(watermark_path)

    ll, details = dwt_ll(cover, wavelet)
    if watermark.shape != ll.shape:
        raise ValueError(
            f"Watermark must have LL dimensions {ll.shape}; "
            f"received {watermark.shape}. Resize it before embedding."
        )

    # Binarize watermark to values 0 or 1.
    w = (watermark >= 0.5).astype(np.float64)

    # SVD of the cover's LL band: LL = U @ diag(s) @ Vt.
    U, s, Vt = np.linalg.svd(ll, full_matrices=False)
    S = np.diag(s)

    # Paper's central operation: modify the LL singular-value matrix
    # by adding alpha times the binary watermark.
    S_watermarked = S + alpha * w
    ll_watermarked = U @ S_watermarked @ Vt

    watermarked = pywt.idwt2((ll_watermarked, details), wavelet)
    # IDWT can differ by one pixel for odd input dimensions.
    watermarked = watermarked[: cover.shape[0], : cover.shape[1]]
    save_gray(output_path, watermarked)

    # Store original-cover decomposition data for non-blind extraction.
    np.savez_compressed(
        key_path,
        U=U,
        s=s,
        Vt=Vt,
        alpha=np.asarray(alpha),
        wavelet=np.asarray(wavelet),
        cover_shape=np.asarray(cover.shape),
        watermark_shape=np.asarray(w.shape),
    )

    mse = float(np.mean((cover - watermarked) ** 2))
    psnr = float("inf") if mse == 0 else float(10 * np.log10(1.0 / mse))
    return {"mse": mse, "psnr_db": psnr}


def extract(
    cover_path: str | Path,
    watermarked_path: str | Path,
    key_path: str | Path,
    output_path: str | Path,
    threshold: float = 0.5,
) -> dict[str, float]:
    """
    Extract watermark. The original cover is required (non-blind method).

    The cover decomposition is loaded from the key file. The original cover
    path is checked for dimensions, making accidental key/image mismatch
    easier to detect.
    """
    cover = load_gray(cover_path)
    attacked = load_gray(watermarked_path)

    with np.load(key_path) as key:
        U = key["U"]
        s = key["s"]
        Vt = key["Vt"]
        alpha = float(key["alpha"])
        wavelet = str(key["wavelet"].item())
        expected_shape = tuple(key["cover_shape"].tolist())

    if cover.shape != expected_shape:
        raise ValueError(
            f"Original cover dimensions {cover.shape} do not match key "
            f"dimensions {expected_shape}."
        )
    if attacked.shape != expected_shape:
        raise ValueError(
            f"Watermarked image dimensions {attacked.shape} do not match "
            f"the original cover {expected_shape}. Geometric attacks that "
            "change image dimensions need registration/alignment first."
        )

    ll_attacked, _ = dwt_ll(attacked, wavelet)

    # Project attacked LL coefficients into the original cover's SVD basis.
    # Ideally: U.T @ LL_stego @ V = diag(s) + alpha * watermark.
    recovered_matrix = U.T @ ll_attacked @ Vt.T
    watermark_estimate = (recovered_matrix - np.diag(s)) / alpha

    # The embedded watermark is real-valued binary; threshold its estimate.
    extracted = (watermark_estimate >= threshold).astype(np.float64)
    save_gray(output_path, extracted)

    return {
        "estimated_min": float(np.min(watermark_estimate)),
        "estimated_max": float(np.max(watermark_estimate)),
        "threshold": float(threshold),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Non-blind DWT-SVD watermarking")
    sub = parser.add_subparsers(dest="command", required=True)

    p_embed = sub.add_parser("embed", help="embed a binary watermark")
    p_embed.add_argument("--cover", required=True)
    p_embed.add_argument("--watermark", required=True)
    p_embed.add_argument("--output", required=True)
    p_embed.add_argument("--key", required=True)
    p_embed.add_argument("--alpha", type=float, default=0.08)
    p_embed.add_argument("--wavelet", default="haar")

    p_extract = sub.add_parser("extract", help="extract watermark (non-blind)")
    p_extract.add_argument("--cover", required=True)
    p_extract.add_argument("--watermarked", required=True)
    p_extract.add_argument("--key", required=True)
    p_extract.add_argument("--output", required=True)
    p_extract.add_argument("--threshold", type=float, default=0.5)

    args = parser.parse_args()
    if args.command == "embed":
        metrics = embed(
            args.cover, args.watermark, args.output, args.key,
            alpha=args.alpha, wavelet=args.wavelet
        )
        print(f"Watermarked image saved: {args.output}")
        print(f"Extraction key saved: {args.key}")
        print(f"MSE: {metrics['mse']:.8f}")
        print(f"PSNR: {metrics['psnr_db']:.2f} dB")
    else:
        metrics = extract(
            args.cover, args.watermarked, args.key, args.output,
            threshold=args.threshold
        )
        print(f"Extracted watermark saved: {args.output}")
        print(f"Estimated watermark range: "
              f"{metrics['estimated_min']:.4f} .. {metrics['estimated_max']:.4f}")


if __name__ == "__main__":
    main()
