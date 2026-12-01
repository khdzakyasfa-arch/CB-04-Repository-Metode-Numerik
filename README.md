# LK-04 Metode Numerik 2026
Estimasi luas awan konvektif (Simpson 1/3 dan 3/8) dan ekstraksi tepi (beda terpusat) dari citra Convective Cloud Coverage BMKG/JMA, 2026-12-01 02.40 UTC.

## Struktur
- `lk04_numerik.py`: skrip utama
- `data/HCAI_CVC_Indonesia.webp`: citra sampel
- `hasil/grafik_analisis.png`: grafik analisis (dibuat oleh skrip)
- `LK04_Metode_Numerik_2026.docx`: lembar kerja jawaban

## Menjalankan
```
pip install -r requirements.txt
python lk04_numerik.py
```
Citra baru: ganti `IMG` dan sesuaikan `X0, Y0, X1, Y1` serta kalibrasi lon/lat di skrip.

## Anggota
1. Khaizuran Dzaky Asfa - 255150200111007
2. Dikardo Siahaan - 255150200111040