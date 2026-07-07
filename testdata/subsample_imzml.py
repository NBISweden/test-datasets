#!/usr/bin/env python3
"""Subsample a large imzML/ibd pair into a small one for testing.

The default strategy is a **spatial crop**: keep a small rectangular window of
pixels (a real tissue ROI plus some surrounding background). This shrinks the
`.ibd` roughly in proportion to the pixel count kept, while preserving genuine
spatial structure — so the crop still exercises tissue masking, section
labelling and per-pixel processing, unlike a random pixel subset.

All acquisition metadata that the pipeline auto-detects is carried over from the
source: acquisition mode (continuous/processed), centroid/profile, polarity,
instrument type and pixel size. The output is a valid imzML/ibd pair (new UUID).

Examples
--------
  # centred 40×40 window (default), reindexed to a compact 1-based grid:
  pixi run -e rule2 python tools/subsample_imzml.py \
      --input BIG.imzML --output small.imzML

  # a precise ROI in the ORIGINAL coordinate system (inclusive bounds):
  ... --bbox 120 80 169 129            # x0 y0 x1 y1  → 50×50 region

  # every 4th pixel in x and y (coarse whole-image downsample):
  ... --stride 4
"""
from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from pyimzml.ImzMLParser import ImzMLParser
from pyimzml.ImzMLWriter import ImzMLWriter

_NS = "http://psi.hupo.org/ms/mzml"

# Accessions the pipeline auto-detects; carried over verbatim from the source.
_MODE = {"IMS:1000030": "continuous", "IMS:1000031": "processed"}
_CENTROID = {"MS:1000127": True, "MS:1000128": False}
_POLARITY = {"MS:1000130": "positive", "MS:1000129": "negative"}
_INSTRUMENT_ACC = {"MS:1000079", "MS:1000484", "MS:1000084"}
_PIXELSIZE_ACC = {"IMS:1000046", "IMS:1000047"}


def _read_source_meta(imzml_path: Path) -> dict:
    """Scan the source imzML header for mode/centroid/polarity + the instrument
    and pixel-size cvParam elements to copy into the output."""
    meta = {"mode": "processed", "centroid": True, "polarity": None,
            "cv_to_copy": []}
    for _, elem in ET.iterparse(imzml_path, events=("end",)):
        tag = elem.tag.split("}")[-1]
        if tag == "cvParam":
            acc = elem.get("accession", "")
            if acc in _MODE:
                meta["mode"] = _MODE[acc]
            elif acc in _CENTROID:
                meta["centroid"] = _CENTROID[acc]
            elif acc in _POLARITY:
                meta["polarity"] = _POLARITY[acc]
            elif acc in _INSTRUMENT_ACC or acc in _PIXELSIZE_ACC:
                # keep a detached copy of the element to re-inject after writing
                meta["cv_to_copy"].append({k: v for k, v in elem.attrib.items()})
        # keep memory bounded on huge files: spectrum elements aren't needed here
        if tag == "spectrum":
            elem.clear()
    return meta


def _select_indices(coords, args) -> list[int]:
    """Return the source-pixel indices to keep, per the chosen strategy."""
    xs = np.array([c[0] for c in coords])
    ys = np.array([c[1] for c in coords])
    if args.bbox:
        x0, y0, x1, y1 = args.bbox
        mask = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)
    elif args.stride and args.stride > 1:
        mask = ((xs - xs.min()) % args.stride == 0) & ((ys - ys.min()) % args.stride == 0)
    else:  # centred crop (default)
        w, h = args.center_crop
        cx = (xs.min() + xs.max()) / 2.0
        cy = (ys.min() + ys.max()) / 2.0
        x0, x1 = cx - w / 2.0, cx + w / 2.0
        y0, y1 = cy - h / 2.0, cy + h / 2.0
        mask = (xs >= x0) & (xs < x1) & (ys >= y0) & (ys < y1)
    idx = np.nonzero(mask)[0]
    if args.max_pixels and len(idx) > args.max_pixels:
        idx = idx[: args.max_pixels]
    return idx.tolist()


def _patch_output(out_imzml: Path, cv_to_copy: list[dict]) -> None:
    """Re-inject the source's instrument + pixel-size cvParams (pyimzml writes
    mode/centroid/polarity, but not these)."""
    if not cv_to_copy:
        return
    ET.register_namespace("", _NS)
    tree = ET.parse(out_imzml)
    root = tree.getroot()

    def q(t):
        return f"{{{_NS}}}{t}"

    instr = root.find(f".//{q('instrumentConfiguration')}")
    if instr is None:
        instr = root.find(f".//{q('scanSettings')}")
    if instr is None:
        instr = root.find(f".//{q('run')}")
    scan = root.find(f".//{q('scanSettings')}")
    for attrib in cv_to_copy:
        acc = attrib.get("accession", "")
        parent = scan if acc in _PIXELSIZE_ACC else instr
        if parent is None:
            continue
        if parent.find(f"{q('cvParam')}[@accession='{acc}']") is None:
            parent.append(ET.Element(q("cvParam"), attrib))
    tree.write(out_imzml, xml_declaration=True, encoding="utf-8")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, type=Path, help="Source .imzML (its .ibd must sit beside it).")
    p.add_argument("--output", required=True, type=Path, help="Destination .imzML (writes .ibd too).")
    sel = p.add_mutually_exclusive_group()
    sel.add_argument("--center-crop", nargs=2, type=int, metavar=("W", "H"), default=[40, 40],
                     help="Keep a W×H window centred on the acquisition (default: 40 40).")
    sel.add_argument("--bbox", nargs=4, type=int, metavar=("X0", "Y0", "X1", "Y1"),
                     help="Keep pixels with X0<=x<=X1 and Y0<=y<=Y1 (original coords, inclusive).")
    sel.add_argument("--stride", type=int, help="Keep every Nth pixel in x and y.")
    p.add_argument("--keep-coords", action="store_true",
                   help="Keep original pixel coordinates (default: reindex to a compact 1-based grid).")
    p.add_argument("--max-pixels", type=int, default=None, help="Safety cap on pixels kept.")
    # Spectral thinning — essential for peak-dense (FTICR) data, where the size is
    # dominated by peaks-per-pixel, not pixel count. These keep REAL peaks, just fewer.
    p.add_argument("--top-k-peaks", type=int, default=None,
                   help="Keep only the K most-intense peaks per pixel (real peaks, full m/z range).")
    p.add_argument("--mz-range", nargs=2, type=float, metavar=("MIN", "MAX"), default=None,
                   help="Keep only peaks with MIN<=m/z<=MAX.")
    p.add_argument("--polarity", choices=["positive", "negative"], default=None,
                   help="Stamp polarity into the output header (default: copy from source; use this "
                        "if the source lacks a polarity CV term).")
    args = p.parse_args()

    src_ibd = args.input.with_suffix(".ibd")
    if not args.input.exists() or not src_ibd.exists():
        p.error(f"input .imzML and its .ibd must both exist ({args.input}, {src_ibd})")
    args.output.parent.mkdir(parents=True, exist_ok=True)

    meta = _read_source_meta(args.input)
    parser = ImzMLParser(str(args.input))
    coords = [(c[0], c[1]) for c in parser.coordinates]
    keep = _select_indices(coords, args)
    if not keep:
        p.error("selection kept 0 pixels — widen --center-crop / --bbox / --stride")

    # reindex kept coords to a compact 1-based grid unless --keep-coords
    kept_xy = [coords[i] for i in keep]
    if args.keep_coords:
        out_xy = kept_xy
    else:
        minx = min(x for x, _ in kept_xy)
        miny = min(y for _, y in kept_xy)
        out_xy = [(x - minx + 1, y - miny + 1) for x, y in kept_xy]

    def _thin(mzs, ints):
        """Apply optional m/z-window + top-K peak thinning, keeping m/z order."""
        mzs, ints = np.asarray(mzs), np.asarray(ints)
        if args.mz_range:
            lo, hi = args.mz_range
            m = (mzs >= lo) & (mzs <= hi)
            mzs, ints = mzs[m], ints[m]
        if args.top_k_peaks and len(mzs) > args.top_k_peaks:
            top = np.argpartition(ints, -args.top_k_peaks)[-args.top_k_peaks:]
            top = top[np.argsort(mzs[top])]  # restore ascending m/z
            mzs, ints = mzs[top], ints[top]
        return mzs, ints

    n_peaks_in = n_peaks_out = 0
    with ImzMLWriter(str(args.output), mode=meta["mode"],
                     spec_type="centroid" if meta["centroid"] else "profile",
                     polarity=args.polarity or meta["polarity"]) as w:
        for i, (x, y) in zip(keep, out_xy):
            mzs, ints = parser.getspectrum(i)
            n_peaks_in += len(mzs)
            mzs, ints = _thin(mzs, ints)
            n_peaks_out += len(mzs)
            w.addSpectrum(mzs, ints, (x, y))

    _patch_output(args.output, meta["cv_to_copy"])

    out_ibd = args.output.with_suffix(".ibd")
    src_mb, out_mb = src_ibd.stat().st_size / 1e6, out_ibd.stat().st_size / 1e6
    ppp_in = n_peaks_in / max(len(keep), 1)
    ppp_out = n_peaks_out / max(len(keep), 1)
    print(f"[OK] {len(coords)} → {len(keep)} pixels  |  ~{ppp_in:.0f} → {ppp_out:.0f} peaks/pixel  |  "
          f"ibd {src_mb:.1f} MB → {out_mb:.2f} MB ({out_mb / src_mb * 100:.1f}%)")
    print(f"     mode={meta['mode']} centroid={meta['centroid']} "
          f"polarity={args.polarity or meta['polarity']} "
          f"cvParams carried: {[a['accession'] for a in meta['cv_to_copy']]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
