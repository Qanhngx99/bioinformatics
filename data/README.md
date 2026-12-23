# Dữ liệu

## 1. Các file

| File | Nội dung | 
|---|---|
| `sequences.csv` | Bảng metadata tải từ NCBI Virus (13 cột, gồm `Accession`, `Genotype`, `Isolate_Strain`, `Length`, `Nuc_Completeness`, `Geo_Location`, `Host`, `Collection_Date`...). Chưa lọc. | 
| `sequences.fasta` | Chuỗi nucleotide tải cùng bộ lọc với `sequences.csv`. | 
| `sample.fasta` | 100 trình tự HA **chưa gióng hàng**. Header chỉ gồm accession. | 
| `metadata.csv` | Mỗi dòng một trình tự: `accession, strain, year, country, region, host, length, group`. | 
| `log_loc.csv` | Nhật ký các bước lọc (`buoc, so_dong`). | 
| `aln_NW_star.fasta` | Alignment do code tự cài (Needleman–Wunsch + Ngôi sao). | 
| `aln.fasta` | Bản sao của `aln_NW_star.fasta`, dùng để dựng cây. | 
| `aln_MEGA.fasta` | Alignment xuất từ MEGA, dùng để đối chiếu với `aln_NW_star.fasta`. | 

## 2. Cách tái tạo

**Nguồn:** NCBI Virus (https://www.ncbi.nlm.nih.gov/labs/virus/vssi/).

**Bộ lọc trên NCBI Virus:**
- Taxon: Influenza A virus (taxid 11320)
- Segment: 4 (gen HA)
- Host: Homo sapiens
- Nucleotide completeness: complete
- Genotype: H1N1
- Tải cả bảng metadata (CSV) và chuỗi nucleotide (FASTA) với cùng bộ lọc, lưu thành `sequences.csv` và `sequences.fasta`.

**Các bước tạo file** (cố định hạt giống `random_state = 42`):

1. `src/alignment/data_prep.ipynb`: đọc `sequences.csv`, `sequences.fasta` → ghi `sample.fasta`, `metadata.csv`, `log_loc.csv`.
2. `src/alignment/alignment.ipynb`: đọc `sample.fasta` → ghi `aln_NW_star.fasta`. Sau đó **sao chép thủ công** thành `aln.fasta` để M2, M3, M4 dựng cây.
3. Alignment bằng MEGA: làm thủ công theo hướng dẫn trong `src/alignment/alignment.ipynb`, lưu thành `aln_MEGA.fasta`.

