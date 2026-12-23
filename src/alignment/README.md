# Dữ liệu, gióng hàng và chỉ số đa dạng di truyền

## 1. Mục đích

Chuẩn bị dữ liệu đầu vào cho cả nhóm: lọc và lấy mẫu trình tự gen HA từ NCBI Virus, tự cài gióng hàng (Needleman–Wunsch + thuật toán Ngôi sao) rồi đối chiếu với MEGA, và tự cài các chỉ số đa dạng di truyền S, π, D_xy, F_ST. Thống kê và nhận xét kết quả nằm trong báo cáo của nhóm, không lặp lại ở đây.

## 2. Các file

- Notebook: `data_prep.ipynb`, `alignment.ipynb`, `evaluation.ipynb` (trong thư mục này).
- Dữ liệu trong `data/`: `sequences.csv`, `sequences.fasta`, `sample.fasta`, `metadata.csv`, `log_loc.csv`, `aln_NW_star.fasta`, `aln.fasta`, `aln_MEGA.fasta`. Mô tả chi tiết: [../../data/README.md](../../data/README.md).

## 3. Thứ tự chạy

`data_prep` → `alignment` → (chạy UPGMA, có `upgma.nwk`) → `evaluation`. Giữa `alignment` và `evaluation` có hai việc thủ công: xuất alignment từ MEGA và sao chép `aln_NW_star.fasta` thành `aln.fasta`.

`evaluation` chạy sau cùng vì nó dùng `upgma.nwk` của M2 để sắp thứ tự lá trong ma trận nhiệt. Chép `results/UPGMA/upgma.nwk` vào thư mục `BASE` cùng với `aln.fasta` và `metadata.csv` trước khi chạy.

## 4. Chạy trên Google Colab

Ba notebook cần Google Colab; chưa chạy lại được trong môi trường local khi sắp xếp project, nên chỉ có kết quả đã lưu sẵn trong notebook. Cả ba notebook dùng `google.colab`, `drive.mount` và biến `BASE` ở ô 1, nên chạy trên Colab.

1. Upload thư mục `data/` của project lên Google Drive (hoặc upload trực tiếp vào phiên Colab). Với `evaluation.ipynb`, upload thêm `results/UPGMA/upgma.nwk`.
2. Mở từng notebook trên Colab.
3. Ở ô 1, sửa biến `BASE` (đang là `/content/drive/MyDrive/Data_TinSinh`) thành thư mục chứa dữ liệu của bạn. Nếu upload trực tiếp thì dùng `/content`; khi đó bỏ hoặc bỏ qua `drive.mount`.
4. Chọn Runtime → Restart session and run all.

Gói cài thêm trong Colab: `alignment.ipynb` có ô `!pip install -q biopython`; `data_prep.ipynb` tự `pip install` `pycountry_convert` (và `biopython` nếu thiếu). Các gói còn lại (pandas, numpy, matplotlib) có sẵn trên Colab. Các notebook này **không** nằm trong `requirements.txt`.

