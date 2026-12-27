# powgap-lab

Khi nào hầu hết phần tử của một nhóm hữu hạn thỏa `g^n = 1` dù
exponent của nhóm không chia hết `n`? Census exact tỉ lệ nghiệm của
phương trình lũy thừa trong các họ nhóm nilpotent tường minh, từ
khoảng trống xác suất (probability gap) của nhóm abelian tới cơ chế
phá vỡ nó của nhóm unitriangular.

## Nguồn cảm hứng và giới hạn

Paper: Vladimir Yankovskiy, *Absence of Probability Gaps for
Non-Square-Free Power Equations in Finite Groups* (arXiv:2612.39889,
nộp 23/12/2026, https://arxiv.org/abs/2612.39889). Chỉ đọc abstract.
Theo abstract: với mọi `n` không square-free, tỉ lệ phần tử `g` thỏa
`g^n = 1` trong các nhóm nilpotent hữu hạn có derived length bị chặn
mà exponent không chia hết `n` có thể gần 1 tùy ý; và với lũy thừa
nguyên tố `p^k`, `k >= 2`, tác giả dựng họ `G_{p,k,r}` exponent
`p^{k+1}`, derived length bị chặn, tỉ lệ phần tử có order không chia
hết `p^k` là `Theta_{p,k}(1 / log |G|)`.

Lab này **không tái lập** họ dựng hay chứng minh của paper. Nó tự
hình thức hoá các họ nhóm tường minh để nhìn thấy cơ chế: nhóm
abelian (tập nghiệm là nhóm con nên có gap), tích nửa trực tiếp
`C_m ⋊ Q` với `Q` abelian tác động bằng scalar (dihedral,
semidihedral, modular, và họ "amalgamated dihedral"
`C_{2^{k+1}} ⋊ (C_2)^r`), nhóm Heisenberg `UT_3(Z_m)` bằng công thức
lũy thừa đóng, nhóm unitriangular `UT_n(F_p)` nơi
`(I + N)^{p^k} = I + N^{p^k}` trong đặc số `p`, nhóm quaternion tổng
quát, và vài nhóm nhỏ không nilpotent (`S_3`, `A_4`, `S_4`,
`SL_2(F_3)`) để đối chiếu. Mọi tỉ lệ là `Fraction` exact; công thức
đóng đều được đối chiếu census brute-force ở quy mô nhỏ trong test.

## Phát hiện chính (trong các họ này)

- **Abelian có gap sắc tại `1/p`.** Tập nghiệm `{g : g^n = 1}` là
  nhóm con, nên nếu exponent không chia hết `n` thì tỉ lệ nghiệm
  tối đa `1/p` cho nhóm `p`-abelian. Census mọi nhóm abelian
  `2`-nhóm với `log2|G| <= 8`: max đúng `1/2` cho `n = 2, 4, 8`
  (đạt bởi 7/12/11 nhóm); `p = 3`, `n = 9`: max `1/3`; `p = 5`,
  `n = 25`: max `1/5`. Không square-free cũng không giúp gì khi
  nhóm giao hoán.
- **Tích nửa trực tiếp cyclic kẹt ở `3/4` (p = 2) hoặc `1/p`
  (p lẻ).** Census mọi scalar action của `(C_2)^r` lên `C_8/C_16/C_32`
  với `t = m/2`: tỉ lệ nghiệm chỉ nhận hai giá trị `1/2` và `3/4`,
  không bao giờ hơn, dù `r = 1, 2, 3`. Với `p = 3, 5` mọi action cho
  đúng `1/p` — không hơn abelian chút nào. Dihedral, semidihedral
  và neg-modular đạt `3/4`; modular chỉ `1/2`. Họ amalgamated
  dihedral `C_{2^{k+1}} ⋊ (C_2)^r` (mỗi generator nghịch đảo phần
  cyclic, derived length 2) giữ đúng `3/4` với mọi `k, r`: nhóm to
  tùy ý, exponent cố định, nhưng tỉ lệ "xấu" đứng yên `1/4`, nên
  `bad * log2|G|` tăng tuyến tính theo `r` thay vì tiến về hằng số
  như thang `Theta(1/log|G|)` của abstract.
- **Heisenberg `UT_3(Z_{2^k})` cũng đúng `3/4`.** Công thức
  `(a,b,c)^t = (ta, tb, tc + C(t,2)ab)` cho tỉ lệ `g^{2^k} = 1` bằng
  `3/4` với mọi `k >= 2`, trong khi exponent là `2^{k+1}`. Với `p`
  lẻ thì ngược lại: `UT_3(Z_9)` tỉ lệ `g^3 = 1` chỉ `1/27`,
  `UT_3(Z_27)` tỉ lệ `g^9 = 1` là `1/27` — hệ số nhị thức
  `C(p^k,2)` chia hết cho `p^k` giết mất cơ chế. Quaternion tổng
  quát `Q_16, Q_32, Q_64` cũng đúng `3/4` tại nửa exponent.
- **Unitriangular phá rào `3/4` bằng một tích ở góc.** Trong
  `UT_{p^k+1}(F_p)`, `(I + N)^{p^k} = I + N^{p^k}` và phần tử khác
  không duy nhất có thể của `N^{p^k}` là góc trên-phải, bằng tích
  `p^k` phần tử trên đường chéo phụ. Nó triệt tiêu trừ khi mọi phần
  tử đó khác 0, nên tỉ lệ nghiệm là `1 - ((p-1)/p)^{p^k}` trong khi
  exponent là `p^{k+1}`: `UT_5(F_2)` cho `15/16` tại `t = 4`,
  `UT_9(F_2)` cho `255/256 ≈ 99,61%` tại `t = 8`,
  `UT_17(F_2)` cho `65535/65536`; `UT_10(F_3)` cho
  `19171/19683 ≈ 97,40%` tại `t = 9`. Census brute-force khớp công
  thức tại `UT_5(F_2)`, `UT_4(F_3)` (`19/27`), và `UT_6(F_2)` đã
  đạt `51/64` tại `t = 4`.
- **Nhưng cái giá là derived length không bị chặn.** Derived length
  của `UT_n` là số `s` nhỏ nhất với `2^s >= n`, nên họ góc trên có
  derived length `k + 1` tăng theo `k`, và `k` tăng cũng làm exponent
  tăng — khác hẳn họ của abstract, nơi exponent `p^{k+1}` và derived
  length cố định trong khi `|G|` lớn tùy ý và tỉ lệ xấu giảm như
  `1/log|G|`. Ở đây tỉ lệ xấu `2^{-2^k}` giảm nhanh hơn nhiều so
  với `1/log2|G|` (`log2|G| = 36` tại `UT_9(F_2)`, `bad * log2|G|
  ≈ 0,14` và tiến về 0), nhưng đó là vì cả exponent lẫn derived
  length cùng lớn lên. Lab không có họ nào đạt đồng thời ba điều
  kiện của abstract: exponent cố định, derived length bị chặn, tỉ
  lệ xấu tiến về 0 — các họ derived length 2 ở trên đều kẹt `3/4`
  hoặc thấp hơn.
- **Giả thiết nilpotent là thiết yếu.** Ngoài thế giới nilpotent,
  ngay cả `n` square-free cũng có tỉ lệ nghiệm lớn: `A_4` có `3/4`
  phần tử thỏa `g^3 = 1` dù exponent 6, `S_3` có `2/3` thỏa
  `g^2 = 1` dù exponent 6, `S_4` và `SL_2(F_3)` có `3/4` thỏa
  `g^6 = 1` dù exponent 12. Hiện tượng "không có gap" của abstract
  là chuyện riêng của nhóm nilpotent và `n` không square-free.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench.py
```

Thư viện chuẩn thuần, không phụ thuộc ngoài. Benchmark in 11 bảng:
census abelian, census mọi scalar action, họ amalgamated dihedral,
phân phối order, Heisenberg `UT_3(Z_m)`, `UT_n(F_2)` và công thức
góc, `UT_{p^k+1}(F_p)` cho `p` lẻ, các nhóm 2-nhóm có tên, đối chiếu
không nilpotent, ba chế độ tỉ lệ xấu theo `log|G|`, và derived length
bằng census commutator.

## Hướng tiếp theo

- Đọc toàn văn họ dựng `G_{p,k,r}` của paper và đối chiếu cơ chế
  giữ derived length bị chặn trong khi tỉ lệ xấu giảm như
  `1/log|G|`.
- Họ derived length 3 với exponent cố định: tích trung tâm của các
  bản `UT_5(F_2)` dùng chung góc, hoặc `UT_n` trên vành
  `Z_{2^k}` với `n` cố định, đo tỉ lệ xấu theo số bản sao.
- Census mọi nhóm có order `<= 32` (theo trình bày hoán vị/ma trận)
  để tìm max tỉ lệ nghiệm tại `n = 4, 8, 9` ngoài các họ tường minh.
- `n` hợp không square-free (`12, 18, 20`): ghép cơ chế `p`-nhóm với
  phần nguyên tố khác qua tích trực tiếp, tỉ lệ nghiệm nhân nhau.

## English summary

Exact census of the fraction of elements satisfying `g^n = 1` in
explicit finite nilpotent groups, inspired by arXiv:2612.39889
(abstract only; the paper's bounded-derived-length construction is
not reproduced). Abelian p-groups have a sharp probability gap at
`1/p`. Scalar semidirect products `C_m ⋊ (C_q)^r` never exceed `3/4`
for `p = 2` (all actions censused) and give exactly `1/p` for odd
`p`; the amalgamated dihedral family keeps `3/4` at arbitrary size
with derived length 2. Heisenberg `UT_3(Z_{2^k})` and generalised
quaternions also sit at exactly `3/4`. Unitriangular groups break
the barrier through a single corner product: `UT_{p^k+1}(F_p)` has
fraction `1 - ((p-1)/p)^{p^k}` at `t = p^k` with exponent `p^{k+1}`
(e.g. `255/256` for `UT_9(F_2)`), but at the price of derived length
`k + 1` growing with `k`, unlike the paper's fixed-exponent,
bounded-derived-length family with bad fraction `Theta(1/log|G|)`.
Non-nilpotent groups show the hypotheses matter: `A_4` already has
`3/4` of elements with `g^3 = 1` at exponent 6. Pure standard
library; 18 tests, 11 benchmark tables.
