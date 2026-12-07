#!/usr/bin/env python3
"""100-digit Decimal verifier for Grassmannian packing files (m-k-N.txt)."""
import glob
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 100


def parse_file(path):
    base = os.path.basename(path).replace(".txt", "")
    m, k, n = [int(x) for x in base.split("-")]
    lines = [ln.strip() for ln in open(path, "r", encoding="utf-8") if ln.strip()]
    assert len(lines) == n * k, f"{path}: expected {n*k} lines, got {len(lines)}"
    frames = []
    for i in range(n):
        rows = []
        for r in range(k):
            vals = [Decimal(s) for s in lines[i * k + r].split(",")]
            assert len(vals) == m, f"{path}: line {i*k+r} expected {m} entries, got {len(vals)}"
            rows.append(vals)
        frames.append(rows)
    return m, k, n, frames


def raw_ortho_err(frames, k):
    max_err = Decimal(0)
    for U in frames:
        for a in range(k):
            for b in range(k):
                dot = sum(x * y for x, y in zip(U[a], U[b]))
                target = Decimal(1) if a == b else Decimal(0)
                err = abs(dot - target)
                if err > max_err:
                    max_err = err
    return max_err


def mgs(rows, k, m):
    out = [[v for v in row] for row in rows]
    for _ in range(2):
        for a in range(k):
            for b in range(a):
                dot = sum(x * y for x, y in zip(out[a], out[b]))
                out[a] = [x - dot * y for x, y in zip(out[a], out[b])]
            nrm = sum(x * x for x in out[a]).sqrt()
            assert nrm > Decimal("1e-20"), "Rank-deficient frame"
            out[a] = [x / nrm for x in out[a]]
    return out


def min_dc2(frames, k):
    n = len(frames)
    best = Decimal(k)
    for i in range(n):
        Ui = frames[i]
        for j in range(i + 1, n):
            Uj = frames[j]
            ov = Decimal(0)
            for a in range(k):
                ra = Ui[a]
                for b in range(k):
                    dot = sum(x * y for x, y in zip(ra, Uj[b]))
                    ov += dot * dot
            d2 = Decimal(k) - ov
            if d2 < best:
                best = d2
    return best


def main():
    arg = sys.argv[1] if len(sys.argv) > 1 else "packings"
    files = sorted(glob.glob(os.path.join(arg, "*.txt"))) if os.path.isdir(arg) else [arg]
    assert files, f"No .txt files found in {arg}"
    for p in files:
        m, k, n, raw = parse_file(p)
        err = raw_ortho_err(raw, k)
        orth = [mgs(U, k, m) for U in raw]
        d2 = min_dc2(orth, k)
        d2_raw = min_dc2(raw, k)
        assert abs(d2 - d2_raw) < Decimal("1e-38"), f"{p}: raw vs mgs drift"
        assert err < Decimal("1e-38"), f"{p}: raw ortho err {err}"
        print(f"PASS  {os.path.basename(p):12s}  d_c^2={d2:.12f}  raw_ortho_err={err:.2e}")
    print(f"Verified {len(files)}/{len(files)} packings.")


if __name__ == "__main__":
    main()
