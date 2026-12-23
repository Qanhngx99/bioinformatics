# Phát sinh chủng loại và đa dạng di truyền của virus cúm A(H1N1) dựa trên gen HA

Nhóm 07 — MAT3390 Nhập môn Tin sinh học.

Project phân tích 100 trình tự gen HA (1701 nt) của virus cúm A(H1N1) phân lập từ người, thu mẫu 2009–2016, lấy từ NCBI Virus: gióng hàng, tính các chỉ số đa dạng di truyền (S, π, D_xy, F_ST), dựng cây UPGMA và Neighbor-Joining, so sánh hai cây, đánh giá độ tin cậy bằng bootstrap và cây đồng thuận.


## Cấu trúc thư mục

```
bioinformatics/
  README.md  requirements.txt  PhanChiaCongViec.docx
  data/            dữ liệu đầu vào và alignment 
  src/
    alignment/      notebook xử lý dữ liệu, gióng hàng, chỉ số đa dạng (chạy trên Colab) + README
    UPGMA/          m2_upgma.py, M2_UPGMA.ipynb + README
    NJ/             m3_nj.py, neighbor-joining-and-compare.ipynb + README
    bootstrap/      m4_*.py + README (hướng dẫn chạy tích hợp)
  results/
    UPGMA/          dist.csv, upgma.nwk, hình, benchmark gốc của M2
    NJ/             nj.nwk, clade_compare.csv, hình so sánh gốc của M3
    bootstrap/      bảng kết quả tích hợp (.csv)
  trees/           cây Newick tích hợp (UPGMA, NJ, bootstrap, đồng thuận)
  figures/         hình 300 DPI của M4
  scripts/         run_m4.py (toàn trình), manual_example_m4.py
  tests/           test_m4_bootstrap.py
```

## Cài đặt

Cần Python 3.11.

```powershell
python -m venv .venv
.venv\Scripts\activate          # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

## Cách chạy (lấy từ [src/bootstrap/README.md](src/bootstrap/README.md))

Chạy từ thư mục gốc của project:

```powershell
# Chạy 13 unit & integration test
python -m pytest -v tests/test_m4_bootstrap.py

# Ví dụ nhỏ A-E (20 nt, B=4) và ví dụ polytomy
python scripts/manual_example_m4.py

# Toàn trình M1 -> M2 -> M3 -> M4 (B=100, seed=42, khoảng 5,5 phút)
python -u scripts/run_m4.py

# Tái tạo nhanh kiểm chứng, bảng tổng hợp và hình từ 100 cây bootstrap đã lưu (khoảng 15 giây)
python -u scripts/run_m4.py --use-cached-boots
```

Lưu ý: `run_m4.py` ghi đè các file trong `trees/`, `results/bootstrap/`, `figures/`. Các cột thời gian và bộ nhớ trong `results/bootstrap/benchmark_*.csv` thay đổi theo máy.

