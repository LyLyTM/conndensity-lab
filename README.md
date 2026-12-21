# conndensity-lab

Mô phỏng chính xác quy mô nhỏ **mật độ tập đỉnh liên thông** của đồ
thị theo Huiting Cai, Hangdi Chen, Yaojun Chen, *On the density of
connected sets of graphs* ([arXiv:2612.30373v1](https://arxiv.org/abs/2612.30373v1),
nộp 18/12/2026). Đã đọc abstract + toàn văn HTML Mục 1–3: Định lý 1.1
(Haslegrave–Vince: đường đi tối thiểu hoá kích thước trung bình),
Định lý 1.4 (Chen–Ma: `2S − nN ≥ n` khi bậc tối thiểu ≥ 3) với chứng
minh đếm đôi ngắn qua các họ X/Y/W, đồ thị hai phía H/F và đơn ánh φ
(Lemma 2.1–2.6), Hệ quả 1.5 (`D ≥ 2^(n−1)/(2^n − 1)`, đẳng thức chỉ
K_n), và Định lý 1.6 (`D ≤ 5/6 − 6/(5n)`, đẳng thức chỉ K_4) qua
discharging trên cây block-cut mở rộng (Lemma 3.1–3.4, phương trình
(5) và (8)). Lab cài **nguyên văn các đối tượng chứng minh** — họ
X/Y/W/J, cạnh H theo đường cảm sinh, đơn ánh φ của Lemma 2.4, cạnh
thêm của F, V1/V2/V3 và P(G), cây block-cut cùng phép gán charge của
Lemma 3.3 (kể cả trần charge Claim 1), α/β, họ L/I và đơn ánh η của
Lemma 3.4 — và đối chiếu bằng **hai bộ liệt kê độc lập** (oracle tập
con 2^n và reverse-search kiểu Tomita), thư viện chuẩn thuần. Mọi mật
độ là phân số chính xác.

## Phát hiện chính (số chính xác, quy mô nhỏ)

- **Vét cạn đồ thị có nhãn n ≤ 6 khớp mọi định lý, và cực trị rất
  lệch bound trên**: n=4 chỉ K_4 (D=8/15, chạm cả hai bound); n=5
  max D = 76/145 ≈ 0,524 (K_5 bỏ matching 2 cạnh) so bound
  89/150 ≈ 0,593, min D = 16/31 = K_5; n=6 max D = 9/17 ≈ 0,529
  (lăng trụ tam giác) so bound 19/30 ≈ 0,633, min D = 32/63 = K_6.
  Đẳng thức `2S − nN = n` ở phía δ ≥ 3 chỉ xảy ra tại K_n (n ≤ 6),
  đẳng thức bound trên chỉ tại K_4. Min A luôn là đường đi
  (n+2)/3 (Định lý 1.1).
- **Họ necklace lập phương tiến về 5/6 với hệ số khe ~0,87/k, không
  phải 0,3/k**: vòng k kim cương (K_4 bỏ một cạnh) nối thành đồ thị
  3-đều 4k đỉnh cho D = 0,545 / 0,591 / 0,633 / 0,666 / 0,691 /
  0,710 / 0,725 / 0,737 tại k = 2..9 (N tới 1.348.191 tập liên
  thông tại k=9, liệt kê bằng reverse-search), và
  k·(5/6 − D) = 0,577 → 0,726 → 0,802 → 0,838 → 0,855 → 0,863 →
  0,868 → 0,870 tăng đơn điệu, gợi ý giới hạn hệ số quanh 0,87–0,88
  (tức D ≈ 5/6 − 3,5/n theo n) — trong khi Định lý
  1.6 chỉ ép khe ≥ 0,3/k = 1,2/n. Hệ số 6/5 của bài báo sắc nhờ K_4
  nhưng lỏng hơn khoảng 3 lần ở tiệm cận dọc họ cực trị này.
- **Cạnh thêm của F chỉ thật sự cần khi có đỉnh cắt**: vét cạn
  δ ≥ 3, n ≤ 6 không có đỉnh Y nào có bậc H bằng 1 (bậc H phía Y
  là 2/3/4, phía W ≤ 2) nên F = H hoàn toàn; nhưng đồ thị lập
  phương có cầu 10 đỉnh (hai bản K_4 chia nhỏ một cạnh, nối cầu)
  có 118/310 đỉnh Y bậc H = 1 và barbell K_4–K_4 có 104/104 — sau
  khi thêm cạnh theo φ mọi bậc Y ≥ 2 và bậc W ≤ 2 đúng Lemma
  2.5–2.6. Bỏ điều kiện δ ≥ 3 thì construction hỏng thật: đồ thị
  friendship 4 tam giác (δ=2) cho đỉnh W bậc F = 4, đường đi P_8
  cũng 4 — điều kiện bậc tối thiểu chịu lực đúng chỗ Lemma 2.4.
- **Chu trình là trường hợp đẳng thức 2-liên thông ngoài K_n**:
  C_n có 2S − nN = n đúng mọi n = 3..12 và H 2-đều cả hai phía
  (|Y| = |W|), nên bất đẳng thức cho đồ thị 2-liên thông ở cuối
  Mục 2 sắc tại cả chu trình lẫn đồ thị đầy đủ; D(C_n) → 1/2 từ
  trên. Ngược lại phía δ ≥ 3 đẳng thức chỉ K_n ở n ≤ 6.
- **Lemma 3.4 là đẳng thức trên đồ thị lập phương**: |L| = |I|
  chính xác tại necklace k=3 (1626 = 1626), Petersen (570),
  bridged-cubic (326), Q_3 (144), lăng trụ 8 đỉnh (144) — η là song
  ánh; nhưng δ = 3 mà không đều thì lệch hẳn: join H_{8,3} có
  |L| = 12 so |I| = 60, bánh xe W_9 có 140 so 240. Slack phương
  trình (5) trung bình chỉ 2,4 trên necklace so 6,1 Petersen và
  7,5 join — họ cực trị trên gần như bão hoà discharging, họ dày
  thì lãng phí. Lemma 3.3 slack chạm 0 ở mọi n ≤ 6 (1.260 đồ thị
  n=6) và trần charge Claim 1 không vi phạm lần nào trong vét cạn.
- **Thêm cạnh không đơn điệu và bất đối xứng mạnh**: trong
  186.360 chuyển đổi thêm một cạnh giữa đồ thị liên thông n=6,
  D tăng 103.590 lần, giảm 79.890 lần, giữ nguyên 2.880 lần; cú
  nhảy tăng lớn nhất +20/279 ≈ +0,0717 (đóng đường thành chu trình
  kèm dây, D 4/9 → 16/31) gấp 12 lần cú giảm lớn nhất
  −7/1188 ≈ −0,0059. Mật độ thưởng việc đóng vòng, phạt rất nhẹ
  việc làm dày.
- **Hồ sơ kích thước thường không log-concave**: 14.086/26.704 đồ
  thị liên thông n=6 có hồ sơ số tập liên thông theo kích thước
  không log-concave và 216 đồ thị không đơn đỉnh (n=5: 165 và 5).
  Xác suất một đỉnh thuộc tập liên thông ngẫu nhiên đều trải rất
  rộng ngoài họ đối xứng: đầu cầu bridged-cubic 0,816 so đỉnh xa
  0,413; necklace hai loại đỉnh 0,675 (đỉnh bậc-3 trong kim cương)
  so 0,507 (đỉnh nối vòng). Tập liên thông có phần bù cũng liên
  thông: necklace 192/603, Petersen 382/568, chu trình 72/73.
- **Tìm kiếm cục bộ δ ≥ 3 n = 7..12 luôn cho đồ thị (gần) lập
  phương** với D ≈ 0,535 / 0,548 / 0,554 / 0,569 / 0,589 — vẫn dưới
  necklace cùng cỡ (n=12: 0,589 so 0,591) và xa bound trên
  (0,662..0,733); phía min tìm kiếm chạm đúng K_n và bound Hệ quả
  1.5. Họ join H_{n,k} của Chen–Ma nằm trên K_n nhưng tiến về 1/2
  nhanh (n=12, k=3: 0,5056). Đồ thị ngẫu nhiên G(n,p) điều kiện
  δ ≥ 3 có D trung bình 0,51–0,53, giảm theo p. Cây nhị phân đầy
  đủ cao 4 đạt D ≈ 0,616 — cây rậm vượt mọi đồ thị δ ≥ 3 cùng cỡ
  đã đo, đúng tinh thần bound 1/3 cho cây là phía dưới chứ không
  phải trần.

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 25 test
python3 benchmarks/bench_conndensity.py # 15 bảng, khoảng 40 giây
```

## Cấu trúc

- `conndensity_lab/core.py` — đồ thị bitmask, hai bộ liệt kê tập
  liên thông, họ X/Y/W/J, H/F/φ, V1/V2/V3/P(G), block-cut tree +
  charge, α/β, L/I/η, các họ đồ thị (necklace, Petersen, siêu khối,
  join, bridged-cubic, …), vét cạn đồ thị có nhãn.
- `tests/test_conndensity.py` — 25 test: đối chiếu hai bộ liệt kê,
  công thức đường đi/đầy đủ/chu trình, vét cạn n ≤ 6, bậc H/F,
  Lemma 3.3/3.4, phương trình (5)/(8).
- `benchmarks/bench_conndensity.py` — 15 bảng số liệu ở trên.

## Giới hạn

Vét cạn đồ thị có nhãn dừng ở n = 6 (26.704 đồ thị liên thông);
n ≥ 7 là họ có cấu trúc + tìm kiếm cục bộ có hạt giống, không phải
chứng minh cực trị. Necklace đo tới k = 9 (n = 36) bằng liệt kê
reverse-search; hệ số khe giới hạn ~0,87 là suy luận số, chưa phải
định lý. Định nghĩa necklace (vòng kim cương) là họ vòng kim cương
lập phương chuẩn; bài báo trích kết quả D → 5/6 của Vince mà không
định nghĩa lại họ trong toàn văn.

---

## English summary

Exact small-case laboratory for the density D(G) of connected vertex
sets (Cai–Chen–Chen, arXiv:2612.30373v1). The proof objects are
implemented literally — the X/Y/W/J families, bipartite graphs H and
F with the Lemma 2.4 injection, V1/V2/V3 and P(G), the expanded
block-cut tree with Lemma 3.3 discharging charges, and the L/I
families with the Lemma 3.4 injection — and cross-checked by two
independent connected-set enumerators (subset oracle and Tomita-style
reverse search), standard library only, exact Fractions throughout.
Exhaustive labelled graphs up to n=6 confirm Theorems 1.1/1.4/1.6 and
Corollary 1.5, with max D far below the upper bound (9/17 vs 19/30 at
n=6). The cubic diamond-ring necklace reaches D=0.737 at k=9 with
k(5/6−D) rising to 0.870, suggesting a gap coefficient near 0.87/k
versus the 0.3/k forced by the theorem. The added F-edges are only
needed when cut vertices exist (118 of 310 Y-vertices in a bridged
cubic graph; none for δ≥3, n≤6), the construction genuinely fails
without δ≥3 (friendship graph gives W-degree 4), cycles are a second
equality family for 2-connected graphs, Lemma 3.4 is an equality on
cubic graphs, and adding an edge at n=6 can raise D by 0.0717 but
lower it by at most 0.0059.
