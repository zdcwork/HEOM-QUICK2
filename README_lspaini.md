# HEOM-QUICK2 2.13 · lspaini

[English](#english) | [中文](#如何启用)

## 如何启用

在原输入的 `$jobinfo` 内添加 `lsparse=T lspaini=T`，保留其余谱分解等设置。直接从指定初态做时间演化时，输入第一行设为 `4`。例如 [input](readme/example/lspaini/input) 和 [rhoini.data](readme/example/lspaini/rhoini.data) 一起使用。

```fortran
 $jobinfo lsparse=T lspaini=T $end
 $readini lreadini=T lreadfile=T $end
```

首次使用请在独立运行目录操作。程序沿用原有输出文件名，在同一目录反复运行可能覆盖旧的状态文件。以下命令从源码根目录运行示例，要求已编译或已在这里解开配套 Linux 程序包。

```sh
exe="$PWD/bin/heom_quick2"
run=$(mktemp -d ./run-lspaini.XXXXXXXX)
cp readme/example/lspaini/input readme/example/lspaini/rhoini.data "$run/"
(cd "$run" && OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$exe" < input > output)
grep -E 'build_spaini:|nonzero variables|Job finished' "$run/output"
```

示例中 `nrho=4`。文件第一行是元素数 16，其后为按列排列的完整复矩阵。矩阵第 (2,3) 项为 0.1+0.2i，第 (3,2) 项为其复共轭。日志中零阶存储位置应从 4 个增加到 6 个，全部 55 块保留 204 个元素，稠密形式有 880 个。可查看 `rhotime.data` 第一行的上三角实部和虚部。查看完整矩阵时请同时读取 `RDO_td_re.data` 和 `RDO_td_im.data`。

## 开关和输入的关系

- `lspaini` 默认关闭。旧模式仍然依据哈密顿量建表。原 `initialize1_spa` 中四处越过第一块末尾一个位置的循环现已纠正，过去受此影响的算例可能有变化。
- `lspaini=T` 要求 `lsparse=T`。从头初始化需要显式 `lreadini=T`。支持 `lreadfile=T` 从文件读复数、`lreadfile=F lreadmat=T` 从主输入依次读实部和虚部、两者均为 F 时从主输入读对角元。优先使用文件。检查尺寸、厄米性和单位迹，使用投影时还检查初态是否在投影空间内。用户仍需保证正半定性。
- 此模式保留显式初态的优先级，避免随机初猜、Boltzmann 初猜或哈密顿量本征态替代输入。直接初始化时各阶 ADO 置零。`init=0,2` 会进一步求解线性方程，此时该矩阵是初猜。`init=4` 直接演化。`init=7` 使用独立的微扰初态，不支持此开关。
- `init=1,5` 或有存档时的 `init=3` 从新格式 `rho_spa.sav` 恢复。无存档的 `init=3` 使用显式初态。续算时按原程序约定将所需的 `TAPE_*.resume` 复制为 `TAPE.resume`，在时间演化输入中设置 `lresume=T icont=1`。建议沿用原算例的物理参数、截断和分解方式。

## 索引与文件兼容性

[read_spaini.f90](fermion/read_spaini.f90) 预读初态。[build_spaini.f90](fermion/build_spaini.f90) 利用守恒的占据数差构造各层 COO 坐标。对角哈密顿量和对角耦合可以分别跟踪各自旋轨道的占据。存在跃迁时按可守恒的自旋粒子数分组，混合自旋或含时情形保守地使用总粒子数。无法利用粒子数守恒时允许全部位置。此方法可能比最小可达集合多存一些元素。

对于矩阵元 (i,j)，记其占据数差为 Q(i)−Q(j)。对每块 ADO，按其模式组合统计产生和湮灭操作的净变化量。将这一变化量从矩阵元的占据数差中扣除，所得差值需属于初态允许的集合。集合包含零、每个初态非零元对应的差值及其相反数。由此同时覆盖层级间的正向和反向耦合。初态数值单独保存，哈密顿量及导数计算公式保持原样。

- 新模式每次重新生成坐标，跳过旧的 `sparse_index*.data` 和 `sparse_info*.data` 缓存。TD 阶段保留建好的坐标。若检测到哈密顿量连接了当前结构不支持的扇区，程序会停止并报告行列号。
- 开启时，稀疏 `.sav`、`.st`、`.gr` 和断点增加初态及各块的有序坐标，文件会更大。存档以负的层数、断点以负的稀疏总长度区分新旧格式。读回时校验各块长度及坐标。新旧模式的存档不可直接混用。依赖旧二进制布局的外部读取脚本也需要适配，可参考 [test_lspaini.py](tools/test_lspaini.py) 的 `read_state`。
- 旧版计算若已丢失相干项，需从原始初态重新计算。关联函数模块的独立稀疏建表逻辑未随本次改动扩展。

## 编译和验证

已用 Intel Fortran 19.0.5.281、Intel MKL、OpenMP 在 Linux x86-64 上完成全量编译。配套程序动态依赖 MKL 和 Intel OpenMP 运行库。请在已加载相应 Intel 环境的 shell 中执行。共享 COMMON 声明有变动，应完整重编译。以下命令覆盖原 Makefile 的安装目标与库路径，输出到本地 `bin`。

```sh
mkdir -p bin objects objmod
make -B NAME="$PWD/bin/heom_quick2" LIBDIR="-L$MKLROOT/lib/intel64 -I$MKLROOT/include"
python tools/test_lspaini.py bin/heom_quick2
```

回归脚本使用 Python 3 和 NumPy，按 Intel Fortran 在本次环境中的二进制布局读取状态。可另传原版可执行文件作为第二个参数，比较旧模式的四个时间序列文件。测试使用自动清理的临时子目录。

| 验证项 | 本次结果 |
|---|---|
| 单轨道，5 组各 55 个矩阵 | 最终状态最大逐元素绝对差 3.07 × 10⁻¹⁹ |
| 双轨道含跃迁和交换耦合，2 组各 181 个矩阵 | 最终状态最大逐元素绝对差 1.09 × 10⁻¹⁹ |
| 首次求导，单独的测试构建中导出所有层级 | 最大逐元素绝对差 4.02 × 10⁻¹⁸ 以内 |
| 1、2 个 OpenMP 线程 | 7 组稠密与稀疏比较均通过 |
| 断点恢复及稳态转时间演化 | 续算通过数值对照，稳态存档可重新读入并完成传播 |
| 原版与显式关闭开关的对角初态算例 | curr.data、popu.data、engy.data、rhotime.data 逐字节一致 |

这些测试覆盖小型模型、实相干与复相干、主输入和文件输入、旧缓存存在的情形以及重启。尚未完整验证所有投影、截断、谱分解和含时场组合。

## English

### Run the example

HEOM-QUICK2 2.13 can preserve initial coherences when constructing sparse matrices. Add `lsparse=T lspaini=T` to `$jobinfo`. For a fresh run, set `lreadini=T` in `$readini`. Use `init=4` for direct propagation. With `init=0` or `2`, the supplied state serves as the initial guess for the linear solver. The perturbative mode (`init=7`) is unsupported.

From the source root, with Intel Fortran, MKL and OpenMP configured, rebuild all modules and use a separate run directory to protect previous results.

```sh
make -B LIBDIR="-L$MKLROOT/lib/intel64 -I$MKLROOT/include"
exe="$PWD/bin/heom_quick2"
run=$(mktemp -d ./run-lspaini.XXXXXXXX)
cp readme/example/lspaini/{input,rhoini.data} "$run/"
(cd "$run" && OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$exe" < input > output)
grep -E 'build_spaini:|nonzero variables|Job finished' "$run/output"
```

The [example](readme/example/lspaini/input) sets `lreadfile=T`. The first line of [rhoini.data](readme/example/lspaini/rhoini.data) gives the element count, followed by the full complex matrix in column-major order. Here ρ₂₃ = 0.1 + 0.2i. Check the first row of `rhotime.data` for the real and imaginary parts of the upper triangle. Expect six retained positions in the reduced density matrix and 204 across 55 blocks, compared with 880 dense entries.

### Input and restart rules

- With file input disabled, set `lreadmat=T` to supply the real and imaginary matrices in sequence. Otherwise supply the diagonal. The code checks Hermiticity and unit trace. Ensure the state is positive semidefinite. Higher tiers start at zero for fresh direct propagation.
- The code builds sparse coordinates from conserved occupation differences and the signed mode counts of each ADO. If particle number is not conserved, all positions may be retained. The independent correlation-function sparsity routine is unchanged.
- Use a compatible `rho_spa.sav` for `init=1,5` or for `init=3` when available. To resume propagation, copy the selected `TAPE_*.resume` to `TAPE.resume` and set `lresume=T icont=1`. Keep the same model and hierarchy settings. Files written with and without `lspaini` have different layouts.
- Run `python tools/test_lspaini.py bin/heom_quick2` with Python 3 and NumPy to compare small sparse and dense examples. The binary reader assumes the Intel Fortran layout.
