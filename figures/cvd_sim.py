"""Colour-vision simulation of every figure (no Node.js): protanopia and deuteranopia.

Method: Viénot, Brettel & Mollon (1999) dichromat projection in linear RGB (sRGB decoded to linear light,
3x3 matrix, re-encoded). For each figure in figures/out/ writes figures/cvd/<name>_cvd.png with three panels
(original | protanopia | deuteranopia), to be inspected by eye. Also prints, for the palette of figures/common.py,
the smallest pairwise difference (CIE76 in Lab) under each simulation.
Run: env/venv/bin/python figures/cvd_sim.py
"""
import glob, os, sys, itertools
import numpy as np
from PIL import Image, ImageDraw
sys.path.insert(0, os.path.dirname(__file__))
HERE = os.path.dirname(os.path.abspath(__file__))
M = {'protanopia': np.array([[0.11238, 0.88762, 0.0], [0.11238, 0.88762, 0.0], [0.00401, -0.00401, 1.0]]),
     'deuteranopia': np.array([[0.29275, 0.70725, 0.0], [0.29275, 0.70725, 0.0], [-0.02234, 0.02234, 1.0]])}
def lin(c): return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
def enc(c): return np.where(c <= 0.0031308, c * 12.92, 1.055 * np.clip(c, 0, None) ** (1 / 2.4) - 0.055)
def simulate(rgb, kind):
    """rgb: float array (...,3) in 0-1 (sRGB)."""
    with np.errstate(all="ignore"):                      # spurious matmul warnings of the macOS BLAS
        return np.clip(enc(lin(rgb) @ M[kind].T), 0, 1)
def lab(rgb):
    x = lin(np.asarray(rgb, float)) @ np.array([[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]]).T / np.array([0.9505, 1.0, 1.089])
    f = np.where(x > 0.008856, np.cbrt(x), 7.787 * x + 16 / 116)
    return np.stack([116 * f[..., 1] - 16, 500 * (f[..., 0] - f[..., 1]), 200 * (f[..., 1] - f[..., 2])], -1)
def hex2rgb(h): return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255
if __name__ == '__main__':
    os.makedirs(f'{HERE}/cvd', exist_ok=True)
    for p in sorted(glob.glob(f'{HERE}/out/Figure*.png')):
        im = Image.open(p).convert('RGB'); im.thumbnail((1400, 1900)); a = np.asarray(im, float) / 255
        panels = [im] + [Image.fromarray((simulate(a, k) * 255).round().astype('uint8')) for k in M]
        w, h = im.size; out = Image.new('RGB', (3 * w + 40, h + 40), 'white'); d = ImageDraw.Draw(out)
        for i, (pn, name) in enumerate(zip(panels, ['original', *M])):
            out.paste(pn, (i * (w + 20), 40)); d.text((i * (w + 20) + 10, 12), name, fill='black')
        out.save(f'{HERE}/cvd/{os.path.basename(p)[:-4]}_cvd.png'); print('wrote', os.path.basename(p)[:-4] + '_cvd.png')
    import common as C
    pal = {'BLUE (supported / met)': C.BLUE, 'ORANGE (not met)': C.ORANGE, 'PURPLE (no effect of meaningful size)': C.PURPLE, 'YELLOW (inconclusive)': C.YELLOW, 'AQUA': C.AQUA, 'NA_GREY (not applicable)': C.NA_GREY}
    rows = ['pair\tnormal\tprotanopia\tdeuteranopia']
    for (n1, h1), (n2, h2) in itertools.combinations(pal.items(), 2):
        v = [np.linalg.norm(lab(f(hex2rgb(h1))) - lab(f(hex2rgb(h2)))) for f in (lambda x: x, lambda x: simulate(x, 'protanopia'), lambda x: simulate(x, 'deuteranopia'))]
        rows.append(f'{n1} vs {n2}\t' + '\t'.join(f'{x:.0f}' for x in v))
    open(f'{HERE}/cvd/palette_differences.tsv', 'w').write('\n'.join(rows) + '\n'); print('\n'.join(rows))
