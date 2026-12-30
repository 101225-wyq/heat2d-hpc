# H03 · 从串行数据复核正弦算例

按项目 README 生成数据后，在 Heat2D 根目录执行下方命令。将 DIR 换为两个 CSV 所在的同一目录。依赖 NumPy 和 Matplotlib，本机使用已有的 Python 科学计算环境。Agg 后端在无桌面的 WSL 也能保存图片。

```bash
~/.venvs/science/bin/python scripts/plot.py DIR
```

脚本成功时输出文件路径、最细网格的区间数与最大误差，并写入或覆盖 `DIR/verification.png`。若有报错，请先修复输入并重新运行，旧图不代表本次数据。

1. `convergence.csv` 的列为 `N,steps,dt,time,max_error,order`。按 N 递增，首行 order 可空。各档须满足 steps × dt = time = 1/64。
2. `field.csv` 的列为 `i,j,u`，包含最细网格全部边界和内部节点。i 先变，j 向下递增，N 个区间对应 N+1 个节点。保留双精度输出，避免舍入掩盖离散误差。
3. `load_case` 核对网格顺序和尺寸，独立计算 sin(πx) sin(πy) exp(−2π²t)，再核对全场最大绝对误差与 CSV 末行。两者不符时先排查是否混用了不同运行的数据。
4. `plot` 左图显示实测误差，虚线为人为错开高度的二阶斜率参考。右图按节点插值着色，数值复核使用原始节点值。仅比较曲线斜率不能替代 CTest 的逐档数值检查。

复盘时保留两份 CSV、PNG、提交号和自己的计算过程。
