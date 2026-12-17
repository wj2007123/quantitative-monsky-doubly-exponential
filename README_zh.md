**[V3 论文与验证代码 · DOI 10.5281/zenodo.25324227](https://doi.org/10.5281/zenodo.25324227)** · [下载 v3.0.0](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/releases/tag/v3.0.0)

# 定量 Monsky 问题的双指数上界

[英文说明](README.md) · [论文 PDF](paper/Monsky-A-v3-review.pdf) · [LaTeX 源码](paper/Monsky-A-v3-review.tex) · [独立审计说明](audit/README.md)

将单位正方形剖分为奇数个非退化三角形，允许 T 形接点。记最大与最小面积之差为 $R$，所有合法剖分的极差下确界为 $\Delta(N)$。

| 证明 | 初始半径 | 下一层半径 | 对所有奇数 $N\ge 11$ 的上界 |
|---|---|---|---|
| V3 正文第 1–5 节 | $1/560$ | $n^3e^2/75$ | $R<2^{-1.10\,2^{N/4}}$ |
| 附录 A 修正后的区间证明 | $1/501$ | $n^3e^2/45$ | $R<\exp(-0.6563\,2^{N/4})$ |

正文在有限维闭盒上一次求解各层的拼接条件，随后沿线段有序舍入，得到二进有理数坐标。附录 A 用有理区间和隐函数定理证明另一组常数。两条路线共享四块外层的几何公式。计算检查的范围不包括正文一般性论证的形式化验证。

结合 [Labbé、Rote、Ziegler 的定理 5.3](https://arxiv.org/abs/1708.02891v3)，上界可推出沿奇数序列 $\log\log(1/\Delta(N))=\Theta(N)$。最优指数仍待确定。有限实例只给出可行上界。

## 复现方法

在仓库根目录使用 Python 3.10 或以上版本运行

```sh
python -m pip install -r requirements.txt
python verify_review.py
```

总入口在临时副本重建并核对两份证书，运行五阶段检查、Issue 1 回归测试、五项审计、附录界值核对和正文样例测试。两个目录的 14 条输入逐项核对，实际为 11 个不同剖分。原始搜索中 H/L 仅表示近似的面积分组。

- `python paper/check.py` 只用标准库核对正文有理数比较和历史样例。
- `python paper/identities.py` 用 SymPy 复核几何恒等式。
- `python paper/test_examples.py` 检查反例、11 至 39 的全部奇数样例以及 39 块的二进有理数证书。
- `python paper/construct.py 39` 数值搜索后用精确分数验算。正文证明不依赖搜索收敛。
- `python audit/run.py` 运行独立审计，包括多边形裁剪和十次代数证书重建。

在 paper 目录用 pdfLaTeX 编译 Monsky-A-v3-review.tex 两遍。两幅图均由 TikZ 绘制。

## 版本与致谢

感谢 Chenxibenxi 在 [Issue 1](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/issues/1) 提供可复现反例，并在 [PR 2](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/pull/2) 修复系数截断和常数取整，补充回归测试及审计程序。[v1.0.0 存档](https://doi.org/10.5281/zenodo.25292557) 早于修复。复核时请注明具体提交。[全部软件版本](https://doi.org/10.5281/zenodo.25292556)可按版本查阅。

[修复版历史说明](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/blob/176ca1040680eb39b8acbd8e14e7f73600fa944f/README_zh.md)保留了早期搜索方法。AI 工具参与探索、代码、论文和验证。软件沿用 [MIT 许可](LICENSE)。
