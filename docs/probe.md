# 单线程推进的硬件计数

[cache_probe.cpp](../tools/cache_probe.cpp) 仅使用 Linux 系统接口 `perf_event_open`，无需 perf 命令行工具。普通用户只对当前调用线程的用户态分组计数。求解器默认构建不依赖此能力。

## 从项目根目录运行

```bash
cmake -S . -B build-counters -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_COUNTERS=ON
cmake --build build-counters --target cache_probe
taskset -c 2 build-counters/cache_probe 256 16 0
taskset -c 2 build-counters/cache_probe 256 16 4
```

若 CPU 2 不在 `taskset -pc $$` 给出的允许集合，换用同一个可用逻辑 CPU。WSL 中绑核限定的是虚拟 CPU。参数依次是每轴内部点数 N、正整数步数、时间分块深度。深度 0 调用原始串行 advance，正数调用 advance_blocked。

也可单独用 G++ 构建并检查非整块尾步。以下为 Bash 命令。

```bash
mkdir -p build-probe
g++ -Iinclude -std=c++17 -O3 -DNDEBUG tools/cache_probe.cpp src/{solver,field,grid,blocked}.cpp -o build-probe/cache_probe
for d in 0 4 4 0; do taskset -c 2 build-probe/cache_probe 511 15 "$d"; done
```

2026-12-21 在本机普通用户下用 G++ 实测 256²、16 步与 511²、15 步，深度 0 和 4 的全场最大绝对差均为 0，四项硬件事件均返回数据。步数为零时程序拒绝输入。以上是接口检查。正式比较时交替顺序、每种配置至少五次，保留原始值、命令、编译选项和绑核设置。

## 如何判断

- 每次调用先计算串行参考场，再对待测实现预热一次、恢复相同初值，启用四项计数，推进一次后关闭计数。初始化、预热、重置和全场检查均在计数区外。差值超过 1e−12 或非有限值时返回失败。
- 每次成功输出 CSV 表头和一行数据。enabled_ns 与 running_ns 为事件组启用和实际调度时长，必须相等且大于零。程序拒绝空记录、周期或指令数为零、事件组未全程调度等情况。耗时和加速比另取独立的墙钟计时。
- 用 cycles、instructions、cache_references、cache_misses 各自除以 N² × steps，得到每次内部点更新的平均事件数。先看同一输入下的中位数和范围。即使引用事件减少，未命中数或运行时间也可能上升。
- 通用缓存事件的含义受 CPU 和虚拟化映射影响。本机 `cat /sys/bus/event_source/devices/cpu/events/{cache-references,cache-misses}` 显示事件编码分别为 0x60/0xff 和 0x64/0x09。这里不将两者直接解释为某一级缓存的访问与未命中，也不用它们推算 DRAM 带宽或宣称带宽饱和。
- 若遇到 perf_event_open 权限或事件支持错误、计数不完整，请保留报错，标明该环境未取得计数。无需提升权限或修改内核配置。仍可进行普通墙钟计时与全场回归。
