**[V3 论文与验证代码 · DOI 10.5281/zenodo.25324227](https://doi.org/10.5281/zenodo.25324227)** · [下载 v3.0.0](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/releases/tag/v3.0.0)

# 定量 Monsky 问题：匹配下界的双指数上界定理与 $n = 11 \ldots 31$ 已验证的剖分

旧版 v1.0.0 存档 [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25292557.svg)](https://doi.org/10.5281/zenodo.25292557)

[English](README.md) | **简体中文**

![引理 1 精确 4-三角形外壳与 90° 旋转螺旋级联示意图](results/figures/spiral_mechanism_schematic.png)

本仓库提供**定量 Monsky 问题（Quantitative Monsky Problem）**中**双指数衰减上界定理**的完整零浮点误差机器认证证明，以及 $n = 11 \ldots 31$ 全部奇数的已验证的剖分证书。定量 Monsky 问题研究将单位正方形 $[0,1]^2$ 剖分为奇数 $n$ 个（允许内部 T-junction 的）非退化三角形时，面积极差的最小可能值：

$$\Delta(n) := \min_{D \in \mathcal{D}_n} \left(\max_{1 \le i \le n} a_i - \min_{1 \le i \le n} a_i\right).$$

---

## 核心主定理

**定理（双指数上界定理）** 对一切奇数 $n \ge 11$，存在显式的螺旋剖分族（$n\equiv 1\pmod 4$ 时另加两片），将单位正方形 $[0,1]^2$ 剖分为 $n$ 个非退化三角形，且满足：

$$\Delta(n) \le \exp\!\bigl(-c \cdot 2^{n/4}\bigr) = 2^{-\Omega(2^{n/4})},$$

其中可严格认证的显式常数为：对所有 $n \equiv 3 \pmod{4}$（$n \ge 11$），$c = 0.9281$；对**全体奇数** $n \ge 11$，$c = 0.6563$（也可推出 $\Delta(n) \le 2^{-0.9468 \cdot 2^{n/4}}$）。

与 Labbé、Rote 和 Ziegler（*Experimental Mathematics* 29(3), 2020; [arXiv:1708.02891](https://arxiv.org/abs/1708.02891)）利用实代数几何证明的双指数下界 $\Delta(n) \ge 1/2^{O(9^n n^2)} = 2^{-2^{O(n)}}$ 联立，本定理直接填平了其超多项式上界 $2^{-\Omega(\log^2 n)}$ 与双指数下界之间的鸿沟，定出了定量 Monsky 问题的**精确双对数渐近阶**：

$$\log\log\!\left(\frac{1}{\Delta(n)}\right) = \Theta(n).$$

这也表明，**单个**递归螺旋组合族即可通过自身倾角平方迭代突破 Labbé–Rote–Ziegler（2020 年修订版第 7.6 节 *"A heuristic argument for an exponential decrease"*）所讨论的单指数 $2^{-\Theta(n)}$ 启发式直觉。

![面积极差双指数衰减趋势与双对数 1/4 斜率验证图](results/figures/doubly_exponential_scaling.png)

---

## 零浮点依赖证明链（三条引理完全闭合）

1. **引理 1 — 精确 4-三角形平方倾角外壳恒等式（`src/verify_shell_identity.py`）**：
   对归一化四边形 $Q(\alpha,\beta) = \mathrm{conv}\{(0,0),(1,0),(1+\alpha,1+\beta),(0,1)\}$，取
   $$\beta = -\frac{\alpha^2}{2+\alpha}, \qquad L_1 = \left(0, \frac{1+\alpha}{2+\alpha}\right), \qquad R_1 = \frac{Q+T}{2},$$
   则 4 个三角形 $(P,Q,L_1),(Q,R_1,L_1),(R_1,T,L_1),(L_1,T,S)$ **恒等严格等面积** $\frac{1+\alpha}{2(2+\alpha)}$，把横向倾角 $\alpha$ 精确平方压缩为纵向倾角 $\beta = O(\alpha^2)$。在最终收尾矩形阶段（$\beta=0$），取 $y_L = \frac{1+\alpha}{2+\alpha}$ 时平均面积 $A_{\mathrm{tot}}/4$ 恰好位于 $[A_1, A_2]$ 的精确中点，归一化面积极差恒为 $\frac{\alpha^2}{2(2+\alpha)^2} \sim \frac{\alpha^2}{8}$。
2. **引理 2 — 对一切 $n \ge 7$ 一致成立的非渐近 $n \mapsto n+4$ 压缩步（`src/prove_lemma2_nonasymptotic.py`）**：
   将 4-三角形外壳沿 $EF$ 拼接至内层等面积 $n$-剖分曲线 $\alpha = f_n(\beta)$ 上，保持 $SF$ 共线延伸，横向归一化后再作对角线反射 $(x,y)\mapsto(y,x)$。将全体 $n \ge 7$ 紧化为 $\tau = 1/n \in [0, 1/7]$、$\eta = n^3\varepsilon_n \in [0, 7/10]$，用**纯 `fractions.Fraction` 有理区间算术**一次性对全部 $n \ge 7$ 严格证死：
   - 一维介值定理 + 严格正雅可比行列式 $\det J \ge 1.06 \times 10^7 > 0 \implies$ 唯一 $C^1$ 解；
   - 振幅压缩 $\varepsilon_{n+4} = \frac{n^3}{45}\varepsilon_n^2$（`|\alpha_next|/eps_{n+4} <= 0.9535 < 1`）、内层定义域包含（`|\beta|/eps_n <= 0.0094 < 1`）与归纳不变式 $\eta_{n+4} < 0.043 < 7/10$；
   - 导数收缩 $|f'_{n+4}| \le 0.03144 < 1/2$、外壳几何正性 $y_L \in [0.470, 0.531] \subset (0,1)$ 以及拼接边 $EF$ 两侧严格半平面分离；
   - 最终单位正方形收尾阶段严格满足 $R(n+4) \le \frac{n}{30}\varepsilon_n^2 < \frac{n}{16}\varepsilon_n^2$。
3. **引理 3 — $n_0 = 7$ 精确有理区间基例与无穷尾和认证（`src/certify_doubly_exponential_theorem.py`）**：
   在 $[-1/501, 1/501]^2$ 上用纯 `Fraction` 区间算术认证 7-三角形 $(+,-,+,-,-,+)$ 闭合多项式 $\Psi_7^+(\alpha,\beta)=0$ 满足 $|f_7(\beta)| \le 1/501$、$|f'_7(\beta)| \le 0.1631 < 1/4$ 及全部几何正性不等式；再结合初等单调性 $\Delta(n+2) \le \frac{n}{n+2}\Delta(n)$ 即对全体奇数 $n \ge 11$ 得证。

---

## 已验证的剖分总表（$n = 11 \ldots 31$）

独立入口用有理数核验 14 条数据的边界、正面积、面积和与两两分离。三个冠军文件和阶梯前三项重复，共 11 个不同剖分。另两个十一片例子由[交叉验证脚本](audit/README.md)核验。有理数实例中的 H/L 表示近似分组。表中的文献值仅供比较，不代表全局最优或优先权认定。

| $n$ | 文献比较值 | **极差 $R$ 的近似值** | 对照倍率 | 构型 / 来源 | 证书文件 |
|---:|---|---:|---:|---|---|
| **11** | Mansow (2003) `1212221`: `4.152e-6` | **`5.682252481211e-8`** | **$73.1\times$** | 非可分新原语 $N=11, B=6, t=3, j=2$ ($6H+5L$) | `CHAMPION_n11_CERTIFIED.json` |
| **11** *(亚军)* | 同上 | **`1.279826881267e-7`** | **$32.4\times$** | 非可分新原语 $N=11, B=7, t=2, j=2$（$n=15..31$ 种子） | `RUNNERUP_n11_CERTIFIED.json` |
| **11** *(纯代数)* | 同上 | **`3.594190610613e-7`** | **$11.55\times$** | `7_pmpmmp + 4R`，$\mathbb{Q}(r_*)$ 不可约 10 次最小多项式认证 | `EXACT_ALGEBRAIC_CERTIFICATE_n11_7plus4.json` |
| **13** | 继承 Mansow: `3.513e-6` | **`3.595180915976e-9`** | **$977.1\times$** | $n=9$ 原语 B + 4-三角形外壳 ($6H+7L$) | `CHAMPION_n13_CERTIFIED.json` |
| **15** | LRZ (2020) Table 2: `1.0574e-6` | **`7.939526194177e-12`** | **$1.33 \times 10^5\times$** | $n=11$ 亚军原语 + 4-三角形顶外壳 | `CHAMPION_n15_CERTIFIED.json` |
| **17** | LRZ (2020) Table 2: `6.942e-8` | **`7.186796874761e-15`** | **$9.66 \times 10^6\times$** | 螺旋阶梯 (LB) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **19** | LRZ (2020) Table 2: `8.410e-8` | **`7.383125472265e-20`** | **$1.14 \times 10^{12}\times$** | 螺旋阶梯 (TL) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **21** | LRZ (2020) Table 2: `1.116e-8` | **`1.159523459117e-25`** | **$9.62 \times 10^{16}\times$** | 螺旋阶梯 (LBR) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **23** | LRZ (2020) Table 2: `7.072e-9` | **`2.177731471392e-35`** | **$3.25 \times 10^{26}\times$** | 螺旋阶梯 (TLB) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **25** | LRZ (2020) Table 2: `1.491e-9` | **`9.008757112264e-47`** | **$1.66 \times 10^{37}\times$** | 螺旋阶梯 (LBRT) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **27** | LRZ (2020) Table 2: `2.532e-10` | **`5.078575879614e-66`** | **$4.99 \times 10^{55}\times$** | 螺旋阶梯 (TLBR) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **29** | LRZ (2020) Table 2: `1.805e-11` | **`1.334448595833e-88`** | **$1.35 \times 10^{77}\times$** | 螺旋阶梯 (LBRTL) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **31** | LRZ (2020) Table 2: `4.892e-12` | **`6.295566583639e-127`** | **$7.77 \times 10^{114}\times$** | 螺旋阶梯 (TLBRT，465 对 SAT) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |

*（关于 $n = 9$ 的 $17.54\times$ 上界突破及固定拓扑精确极小极大证明，请参见姊妹仓库 [`quantitative-monsky-n9`](https://github.com/wj2007123/quantitative-monsky-n9)，DOI：[`10.5281/zenodo.25288391`](https://doi.org/10.5281/zenodo.25288391)。）*

---

## 一键独立复现

### 方式一：零依赖纯标准库验证（< 1 秒）
仅依赖 Python 3 内置 `fractions.Fraction`，无需安装任何第三方包：
```bash
python verify_records_standalone.py
```

### 方式二：五阶段全量零浮点依赖认证套件（约 10 秒）
```bash
pip install -r requirements.txt
python verify_all.py
```
依次执行：
1. **阶段 1（`tests/test_verifier.py`）**：9/9 对抗式防作弊单测；
2. **阶段 2（`verify_records_standalone.py`）**：全部 14 份精确有理证书（至 $n=31$ 的 $6.2956\times 10^{-127}$）；
3. **阶段 3（`src/verify_shell_identity.py`）**：引理 1（精确 4-三角形外壳与零折角拼接）SymPy 符号认证；
4. **阶段 4（`src/prove_lemma2_nonasymptotic.py`）**：引理 2（对一切 $n \ge 7$ 一致成立的非渐近紧化区间证明与收尾阶段界）纯 `Fraction` 认证；
5. **阶段 5（`src/certify_doubly_exponential_theorem.py`）**：引理 3（$n_0 = 7$ 精确区间基例）与显式双指数常数认证。

### 交叉验证与回归测试

在仓库根目录运行 `python audit/run.py` 和 `python -m unittest discover -s tests -p test_certification.py`。[复核说明](audit/README.md)列出了独立算法、基例半径改为 $1/501$ 的理由、有理证书格式与旧版舍入问题的复现方法。

### 可选：编译 C++17 $n=11$ 搜索引擎
$n=11$ 冠军构型由多线程 C++17 引擎（`src/cpp/search_n11.cpp`）横跨 $N \in \{9,10,11,12,13\}$ 全部五层筛选 **24,779,009** 个唯一拓扑发现：
```bash
g++ -O3 -march=native -std=c++17 -pthread src/cpp/search_n11.cpp -o src/cpp/search_n11
```

---

## 致谢与 AI 辅助说明

本项目在探索、搜索程序编写、符号/区间认证脚本实现及文档润色过程中使用了 AI 编程与数学推理辅助工具。仓库中全部数学定理、符号恒等式、非渐近有理区间界与精确分数构型证书均由所附确定性验证脚本在零浮点信任下独立验真，并经作者逐项审阅确认；作者对全部数学结论负完全责任。

---

## 引用方式（BibTeX）

如果本仓库的证明脚本、定理证书或精确有理构型对你的研究有帮助，请使用以下格式引用：

```bibtex
@software{ji_2026_monsky_doubly_exponential,
  author       = {Ji, Wangkailai},
  title        = {{Quantitative Monsky Problem: Doubly-Exponential Upper Bound Delta(n) <= exp(-c * 2^(n/4)) and Certified Exact Rational Records for n = 11..31}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25292557},
  url          = {https://doi.org/10.5281/zenodo.25292557}
}
```

---

## 开源协议

基于 [MIT License](LICENSE) 开源发布。
