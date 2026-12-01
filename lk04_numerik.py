"""LK-04 Metode Numerik: luas awan konvektif (Simpson 1/3 & 3/8) + ekstraksi tepi (beda terpusat)
Citra: BMKG/JMA Convective Cloud Coverage, 2026-12-01 02.40 UTC"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

IMG = "data/HCAI_CVC_Indonesia.webp"
# kalibrasi dari tick peta: 90E x=84, 140E x=927 ; 10N y=90, 10S y=425
X0, Y0, X1, Y1 = 84, 90, 1010, 511            # area peta (tanpa colorbar)
DLON = 50 / (927 - 84)                        # derajat/piksel
DLAT = 20 / (425 - 90)
R = 111.32                                    # km per derajat di ekuator

a = np.array(Image.open(IMG).convert("RGB")).astype(float)[Y0:Y1, X0:X1]
# 1. Segmentasi: piksel merah = awan konvektif
mask = ((a[..., 0] > 180) & (a[..., 1] < 110) & (a[..., 2] < 110)).astype(float)
H, W = mask.shape
lat = 10 - (np.arange(H) + Y0 - Y0) * DLAT
cell = (R * DLON * np.cos(np.radians(lat)) * R * DLAT)[:, None]   # km2 per piksel (koreksi lintang)

# 2. Fungsi f(x) = luas per kolom (km2) -> integral f dx = luas total
f = (mask * cell).sum(axis=0)                  # km2 per kolom
exact = f.sum()                                # jumlah langsung piksel (pembanding)

def trap(f, h):  return h * (f[0] / 2 + f[1:-1].sum() + f[-1] / 2)
def s13(f, h):
    n = len(f) - 1
    if n % 2: f, n = f[:-1], n - 1
    return h / 3 * (f[0] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum() + f[-1])
def s38(f, h):
    n = len(f) - 1
    n -= n % 3; f = f[:n + 1]
    s = f[0] + f[-1] + 3 * (f[1:-1][np.arange(1, n) % 3 != 0].sum()) + 2 * f[3:-1:3].sum()
    return 3 * h / 8 * s

# Integral kolom: h = 1 piksel, satuan integral = piksel-lebar; luas = sum f -> kalikan h=1
res = {"Jumlah piksel (acuan)": exact, "Trapesium": trap(f, 1), "Simpson 1/3": s13(f, 1), "Simpson 3/8": s38(f, 1)}
print("LUAS AWAN KONVEKTIF (km2)")
for k, v in res.items():
    print(f"{k:24s}{v:16,.1f}  galat relatif {abs(v-exact)/exact*100:7.4f}%")

# 3. Analisis galat pangkas: ulangi dengan langkah h lebih besar (subsampling kolom)
print("\nGALAT vs LANGKAH h (piksel)")
rows = []
for h in (1, 2, 3, 4, 6, 8):
    fh = f[::h]
    t, s1, s3 = trap(fh, h), s13(fh, h), s38(fh, h)
    rows.append((h, *(abs(x - exact) / exact * 100 for x in (t, s1, s3))))
    print(f"h={h}  Trap {rows[-1][1]:7.3f}%  S1/3 {rows[-1][2]:7.3f}%  S3/8 {rows[-1][3]:7.3f}%")

# 4. Diferensial: beda terpusat orde-2 pada intensitas (mask) -> gradien & tepi
gx = np.zeros_like(mask); gy = np.zeros_like(mask)
gx[:, 1:-1] = (mask[:, 2:] - mask[:, :-2]) / 2          # f'(x) ~ (f(x+h)-f(x-h))/2h
gy[1:-1, :] = (mask[2:, :] - mask[:-2, :]) / 2
mag = np.hypot(gx, gy)
edge = mag > 0
print(f"\nPiksel tepi: {int(edge.sum())}  | piksel objek: {int(mask.sum())}  | rasio {edge.sum()/mask.sum():.3f}")
# galat pangkas diferensial: bandingkan h=1 vs h=2 pada profil kolom
f1 = (f[2:] - f[:-2]) / 2
f2 = (f[4:] - f[:-4]) / 4
print(f"Beda terpusat pada f(x): RMS selisih h=1 vs h=2 = {np.sqrt(np.mean((f1[1:-1]-f2)**2)):.3f} km2/piksel")

# 5. Grafik
fig, ax = plt.subplots(2, 2, figsize=(14, 9))
ax[0, 0].imshow(a.astype(np.uint8)); ax[0, 0].set_title("Citra asli (peta)")
ax[0, 1].imshow(mask, cmap="gray"); ax[0, 1].set_title("Segmentasi awan konvektif")
ax[1, 0].imshow(edge, cmap="gray"); ax[1, 0].set_title("Tepi (|grad| beda terpusat)")
hs = [r[0] for r in rows]
for i, n in enumerate(("Trapesium", "Simpson 1/3", "Simpson 3/8")):
    ax[1, 1].plot(hs, [r[i + 1] for r in rows], "o-", label=n)
ax[1, 1].set_xlabel("langkah h (piksel)"); ax[1, 1].set_ylabel("galat relatif (%)")
ax[1, 1].set_title("Analisis galat pangkas"); ax[1, 1].legend(); ax[1, 1].grid(alpha=.3)
for x in ax.flat[:3]: x.axis("off")
plt.tight_layout(); plt.savefig("hasil/grafik_analisis.png", dpi=130)
