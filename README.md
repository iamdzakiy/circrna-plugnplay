# circRNA Plug-and-Play (CIRC / Anabaena + IRES dari pUC57_IRES_HBc)

Platform komputasi untuk merancang dan menilai konstruk circRNA antigen pada satu tulang punggung tetap (sistem CIRC, Shen dkk. 2025).

## Isi
- `src/circrna_pnp/` : rubrik v2.1 (9 gerbang keras + 8 kriteria berbobot), perakitan Gibson, primer (Tm dan struktur sekunder via primer3), peta genetik (plotly), API FastAPI.
- `app.py` : antarmuka Streamlit (peta genetik linear dan sirkular, anggaran panjang, kontrol positif/negatif dengan validasi, kalibrasi gerbang IRES).
- `scripts/length_sweep.py` : uji batas panjang antigen (menghasilkan `data/length_sweep.csv`).
- `tests/` : pytest (10 uji).
- `Dockerfile`, `docker-compose.yml` : UI di port 8501, API di port 8000.

## Aturan plug-and-play
Antigen bebas selama (1) ORF utuh, (2) panjang lingkaran <= `MAX_CIRCLE_NT` = 3000 nt, dan (3) lolos delapan gerbang lain. Unsur tetap di dalam lingkaran 279 nt (E2, HA5, AC30, IRES 189 nt, HA3, E1), sehingga ORF maksimum 2721 nt (906 residu + stop). IRES berasal dari plasmid pUC57_IRES_HBc dan bukan CVB3 (identitas 22%); asalnya belum dikonfirmasi (BLAST direncanakan). Antigen utama: tPA–HBc–MITD (786 nt), GO 0,881.
3000 nt adalah batas rancangan konservatif, bukan batas biokimia: mensirkularisasi RNA sampai 5 kb dengan intron grup I terpermutasi telah dilaporkan (Wesselhoeft dkk., 2018) dan CIRC telah dipakai pada konstruk dystrophin besar (Shen dkk., 2025). Batas dapat dinaikkan dengan mengubah `MAX_CIRCLE_NT` di `rubric_v21.py` setelah diuji di laboratorium.

## Menjalankan
```
pip install -r requirements.txt
streamlit run app.py                        # UI
uvicorn circrna_pnp.api:app --app-dir src   # API (/docs untuk Swagger)
pytest -q
docker compose up --build
```
Endpoint: `/health`, `/antigens`, `/chassis`, `/budget`, `POST /evaluate`, `/controls`.

## Folder data dan analisis (dalam paket zip)
- `data/*.csv`, `Data_olahan_skripsi.xlsx` : data dan hasil olahan (rumus hidup, grafik).
- `r/` : skrip R (ggplot2) untuk visualisasi dan analisis Tahap 3.
- `drawio/`, `figures/` : diagram alir (dapat disunting di draw.io) dan gambar skripsi.
- `thesis_build/` : skrip pembangun skripsi.
