# 串行代码质量检查

在 WSL Ubuntu 的项目根目录运行 [scripts/check.sh](../scripts/check.sh)。需要现有的 Bash、G++、CMake、Ninja、CTest 和 GCC 的 ASan、UBSan 运行库。脚本无需网络或额外的 Python 包。

```bash
./scripts/check.sh
```

脚本使用独立的 build-quality 目录，关闭 MPI 和 OpenMP，开启 BUILD_TESTING。检查器使用 Debug 配置，保留符号和栈帧，采用 `-Og`。GCC 13.3 在 `-O1` 和 ASan、UBSan 同时启用时会在 `std::optional` 内联析构路径报告未初始化警告。[调试与复查记录](pair.md#独立复现)保留了不同配置的对照。仅在构建成功、至少发现一项测试且所有测试通过时返回成功。CTest 的最近一次输出位于 build-quality/Testing/Temporary/LastTest.log。

| 检查 | 能发现的问题 | 如何排查 |
|---|---|---|
| -Wall -Wextra -Wpedantic -Werror | 启用的编译警告都会使构建失败 | 先查第一条诊断中的文件、行号和表达式 |
| AddressSanitizer (ASan) | 部分越界、释放后使用及内存泄漏 | 查报告中的 READ 或 WRITE 和项目内第一个栈帧 |
| UndefinedBehaviorSanitizer (UBSan) | 包括有符号整数溢出在内的多类未定义行为 | 查 runtime error 对应的源码和输入 |
| CTest | 测试已覆盖的坐标、缓冲区和数值错误 | 对照测试期望和首次偏离的计算步骤 |

例如复查一次失败，或核验当前可执行文件使用的动态库。

```bash
ctest --test-dir build-quality --rerun-failed --output-on-failure --no-tests=error
ldd build-quality/heat2d_solve | grep -E 'libasan|libubsan'
```

2026-12-21 首次接入时，在 70422a4 的串行代码上实测 4/4 通过，确认加载 libasan.so.8 和 libubsan.so.1。后续新增串行测试会自动参与检查。若需用 Valgrind 复查，先按 [复现手册](reproduce.md) 更新常规 Debug 构建，使用无 Sanitizer 的程序。

```bash
valgrind --leak-check=full --error-exitcode=9 ./build/solver_tests
```

**覆盖范围**　在同一向量内部访问错误的行可能仍处于合法内存范围，需要非方形网格和数值回归来识别。该脚本不检查线程竞争、MPI 消息配对或 Release 性能。另按复现手册执行并行回归，计时只用 Release。
