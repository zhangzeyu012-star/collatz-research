# 冰雹猜想研究手稿与复算索引

2026 年 12 月 14 日整理 · 157 份手稿 · 113 个 Node.js 脚本 · [回到项目首页](../../README.md)

**冰雹猜想仍未在本项目中得到证明。** 这里收录人与 AI 协作的研究过程，包括候选证明、条件性推导、反例和未完成的尝试。部分早期结论有后续修正。引用前请核对定义、适用条件和后续手稿。文中的外部引文、原创性和全部推理尚未独立复核。

## 从哪里读起

| 想了解的问题 | 建议阅读 | 结论的边界 |
| --- | --- | --- |
| 二元首次穿越能检查多大范围？ | [有限验证与剩余问题](验证说明.md) · [张量几何与首次穿越](算术张量几何与首次穿越.md) | 限定成本为 1 或 2 且发生首次穿越。另见[早期审查](../../docs/review-2026-11-29.md)。 |
| 为什么平均统计仍不能解决逐点问题？ | [稀疏改动的对照](保持入度与任意固定同余的稀疏发散对照.md) · [统计判据的局限](无限稀疏缺陷的统一截断与统计判据的局限.md) | 修改映射产生的发散分量只能检验论证方法，不能作为原猜想的反例。 |
| 规律的奇偶输入能维持多久？ | [两列等差段的长度限制](两列任意整数斜率的奇输入段与统一有限长度限制.md) | 候选界要求总斜率为零，或总斜率为正且满足第 1 节的截距限制。第 7 节给出了未修正的三进估计失效的例子。 |
| 周期模板如何推广？ | [四相移位](四相任意有限移位的秩障碍与整数赋值归约.md) · [反射权重与混合模板](任意周期的反射权重与混合模板的统一排除.md) | 结论依赖模板结构和参数条件。模板的相位数不同于整数轨道的周期长度。 |
| 能否推广到任意固定列数？ | [小系数辅助多项式](小系数辅助多项式与任意固定列数的长截距排除.md) | **未完成**。仅写至第 4 节，后续插值及最终矛盾尚缺。 |

一般轨道未必具备上述结构。仍需排除所有非平凡周期，并证明不存在始终无法回落的无界轨道。

## 复算记录

在仓库根目录执行以下命令。手稿和脚本放在同一目录，以保留脚本间的相对引用。

```sh
cd research/2026-12-14
node check.cjs --test
node check-multishift-rank.cjs
node check-reflection-pairs.cjs
```

整理时用 Node.js v24.24.0 对全部 113 个脚本执行了 `node --check`。另实际运行了上面三条测试。

| 脚本 | 本次观察 |
| --- | --- |
| [check.cjs](check.cjs)（测试模式） | 逐个比对前 1,048,576 个正奇数，结果一致。未在此次归档中重跑完整搜索。 |
| [check-multishift-rank.cjs](check-multishift-rank.cjs) | 计数为 1,152 个子式和 96 次秩检查，并输出 5 组赋值比较。 |
| [check-reflection-pairs.cjs](check-reflection-pairs.cjs) | 408 组反射核对和 6 个有限轨道样本。前 3 个样本的单项余额三进阶为 0、−6、0。 |

这些测试只核对有限实例。单项余额样本与第 155 稿中否定未修正估计的参数族应分别阅读。

## 手稿与脚本对照

按工作记录分组。右栏列出手稿中提到的脚本，同一脚本可能服务于多篇手稿。另有 [check-blocks.cjs](check-blocks.cjs) 用于核对商映射分支。为便于在 GitHub 阅读，整理时转换了数学分隔符，按章节编号恢复了第 130、132、156 稿的段落顺序，并在第 157 稿开头标示其完成情况。


### 首次穿越、奇偶字与扰动矩阵

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 1 | [验证说明](验证说明.md) | [check](check.cjs) |
| 2 | [算术张量几何与首次穿越](算术张量几何与首次穿越.md) | — |
| 3 | [奇偶轨道的重复块下界](奇偶轨道的重复块下界.md) | — |
| 4 | [反向最优性与高复杂度可以共存](反向最优性与高复杂度可以共存.md) | [check-optimal](check-optimal.cjs) |
| 5 | [二次指数级数与等差增长段](二次指数级数与等差增长段.md) | [check-hankel](check-hankel.cjs) |
| 6 | [周期扰动与双素数行列式](周期扰动与双素数行列式.md) | [check-periodic-hankel](check-periodic-hankel.cjs) |
| 7 | [三相扰动的反对称行列式](三相扰动的反对称行列式.md) | [check-skew3](check-skew3.cjs) |
| 8 | [四相扰动的加权矩阵与秩障碍](四相扰动的加权矩阵与秩障碍.md) | [check-skew4](check-skew4.cjs) · [check-skew3](check-skew3.cjs) |

### 全局归约、逆竞争与越界质量

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 9 | [全局归约与两步压缩](全局归约与两步压缩.md) | [check-global-factor](check-global-factor.cjs) |
| 10 | [双端屏障与临界幂可和性](双端屏障与临界幂可和性.md) | [check-two-sided](check-two-sided.cjs) |
| 11 | [有限轨道的峰值与短时放大](有限轨道的峰值与短时放大.md) | — |
| 12 | [近距离回访与分位数下界](近距离回访与分位数下界.md) | [check-returns](check-returns.cjs) |
| 13 | [任意长度逆竞争与精确指数率](任意长度逆竞争与精确指数率.md) | — |
| 14 | [最优祖先倍率的平方尾界](最优祖先倍率的平方尾界.md) | [check-critical-inverse](check-critical-inverse.cjs) |
| 15 | [任意逆竞争的临界同阶估计](任意逆竞争的临界同阶估计.md) | [check-critical-inverse](check-critical-inverse.cjs) |
| 16 | [三进整数中心与逆成本穿越](三进整数中心与逆成本穿越.md) | — |
| 17 | [指定无限字的全深度逆竞争屏障](指定无限字的全深度逆竞争屏障.md) | [check-infinite-gap](check-infinite-gap.cjs) |
| 18 | [四相移位组合与十六点重数界](四相移位组合与十六点重数界.md) | [check-four-orbit](check-four-orbit.cjs) |
| 19 | [首次下降前的越界质量与全局判据](首次下降前的越界质量与全局判据.md) | [check-escape-flux](check-escape-flux.cjs) |
| 20 | [任意时限的临界误差与奇偶字最小代表](任意时限的临界误差与奇偶字最小代表.md) | [check-representative-mass](check-representative-mass.cjs) |
| 21 | [局部线性判据与同尺度大量合流](局部线性判据与同尺度大量合流.md) | [check-merge-scale](check-merge-scale.cjs) |
| 22 | [全历史祖先倍率的有限尺度分布](全历史祖先倍率的有限尺度分布.md) | — |
| 23 | [首次越界终点去重与无界分支最小元](首次越界终点去重与无界分支最小元.md) | [check-first-image](check-first-image.cjs) |
| 24 | [连通分量最小元的配对与纯原子分布](连通分量最小元的配对与纯原子分布.md) | [check-pairing](check-pairing.cjs) |

### 周期、临界增长与三进信息

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 25 | [三倍区间的周期排除与双向下降](三倍区间的周期排除与双向下降.md) | [check-pairing](check-pairing.cjs) |
| 26 | [跨三倍区间的奇偶字计数与周期峰值](跨三倍区间的奇偶字计数与周期峰值.md) | [check-band-code](check-band-code.cjs) |
| 27 | [固定比例区间的精确指数与无理性指数条件](固定比例区间的精确指数与无理性指数条件.md) | [check-window-combinations](check-window-combinations.cjs) |
| 28 | [临界增长轨道的局部统计与模分布](临界增长轨道的局部统计与模分布.md) | — |
| 29 | [临界增长与移动区间的停留上界](临界增长与移动区间的停留上界.md) | — |
| 30 | [三进终点能恢复多少真实过去](三进终点能恢复多少真实过去.md) | [check-backward-decoder](check-backward-decoder.cjs) |
| 31 | [三进概率表与无界轨道的二进区间判据](三进概率表与无界轨道的二进区间判据.md) | [check-trit-energy](check-trit-energy.cjs) |
| 32 | [同尺度合流指数与逆分支整数证书](同尺度合流指数与逆分支整数证书.md) | [check-inverse-pressure](check-inverse-pressure.cjs) |
| 33 | [三进极值的定位与黄金分割反例](三进极值的定位与黄金分割反例.md) | [check-collision-profile](check-collision-profile.cjs) |
| 34 | [全部祖先的平方尾部与精确常数](全部祖先的平方尾部与精确常数.md) | [check-all-ancestors](check-all-ancestors.cjs) |

### 区间收缩、逆树和首次到达

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 35 | [临界时间内到达对数十次幂](临界时间内到达对数十次幂.md) | [check-record-window](check-record-window.cjs) |
| 36 | [任意整数区间的收缩速度与逐点调和上界](任意整数区间的收缩速度与逐点调和上界.md) | [check-record-window](check-record-window.cjs) |
| 37 | [极大合流路径的分段比例与熵界](极大合流路径的分段比例与熵界.md) | [check-inverse-pressure](check-inverse-pressure.cjs) · [check-record-window](check-record-window.cjs) |
| 38 | [联合三进混合与任意增长门槛的首次到达](联合三进混合与任意增长门槛的首次到达.md) | — |
| 39 | [调和祖先权重与临界三进密度](调和祖先权重与临界三进密度.md) | [check-harmonic](check-harmonic.cjs) |
| 40 | [同一终点的线性数量祖先与绝对连续判据](同一终点的线性数量祖先与绝对连续判据.md) | [check-harmonic](check-harmonic.cjs) |
| 41 | [固定奇数的统一正下界与反例分量](固定奇数的统一正下界与反例分量.md) | — |
| 42 | [固定正整数终点的绝对变差与首次到达密度](固定正整数终点的绝对变差与首次到达密度.md) | [check-joint-offset](check-joint-offset.cjs) |
| 43 | [最小祖先不能控制逆树密度](最小祖先不能控制逆树密度.md) | [check-ancestor-ratio](check-ancestor-ratio.cjs) |
| 44 | [有限区间内每个首次落点的下界](有限区间内每个首次落点的下界.md) | [check-first-entry](check-first-entry.cjs) |

### 窗口计数、同步峰与落点分布

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 45 | [双窗口的严格熵缺口](双窗口的严格熵缺口.md) | — |
| 46 | [双倍窗口不下降与稀疏同余式](双倍窗口不下降与稀疏同余式.md) | [check-double-window](check-double-window.cjs) |
| 47 | [任意门槛的幂次例外与首次落点](任意门槛的幂次例外与首次落点.md) | [check-first-entry](check-first-entry.cjs) |
| 48 | [三个半窗与生存指数的定量改进](三个半窗与生存指数的定量改进.md) | [check-three-halves](check-three-halves.cjs) |
| 49 | [二进卷积与变长窗口的加权计数](二进卷积与变长窗口的加权计数.md) | [check-binary-convolution](check-binary-convolution.cjs) · [check-three-halves](check-three-halves.cjs) |
| 50 | [三进表的调和损失与无界分量的同步层](三进表的调和损失与无界分量的同步层.md) | [check-harmonic-loss](check-harmonic-loss.cjs) |
| 51 | [二进提升与临界峰值的双对数增益](二进提升与临界峰值的双对数增益.md) | [check-lifted-peaks](check-lifted-peaks.cjs) |
| 52 | [首次进入小区间前的统一命中上界](首次进入小区间前的统一命中上界.md) | [check-moving-target](check-moving-target.cjs) |
| 53 | [不变分量在固定等差数列中的密度](不变分量在固定等差数列中的密度.md) | — |
| 54 | [截断图的分量大小分布与全局缺口](截断图的分量大小分布与全局缺口.md) | [check-linear-components](check-linear-components.cjs) |
| 55 | [固定峰值倍率的首次落点与分量下界](固定峰值倍率的首次落点与分量下界.md) | — |
| 56 | [分量合并的平均代价与迟配对](分量合并的平均代价与迟配对.md) | [check-linear-components](check-linear-components.cjs) · [check-merge-cost](check-merge-cost.cjs) |
| 57 | [三倍区间的单步平滑与临界时刻同步碰撞](三倍区间的单步平滑与临界时刻同步碰撞.md) | [check-synchronous](check-synchronous.cjs) |
| 58 | [相邻三倍提升的计数合流与返回估计](相邻三倍提升的计数合流与返回估计.md) | — |
| 59 | [指定整数的实数误差分布与同步峰的起点](指定整数的实数误差分布与同步峰的起点.md) | [check-real-correction](check-real-correction.cjs) |
| 60 | [实数误差分布的覆盖数与熵损失](实数误差分布的覆盖数与熵损失.md) | — |
| 61 | [同步峰在多项式长度区间上的集中](同步峰在多项式长度区间上的集中.md) | [check-peak-blocks](check-peak-blocks.cjs) |
| 62 | [精确落点与首次用时的独立性及一致速率](精确落点与首次用时的独立性及一致速率.md) | [check-landing-clock](check-landing-clock.cjs) |
| 63 | [首次落点的稀疏集合上界与对数尖峰](首次落点的稀疏集合上界与对数尖峰.md) | [check-landing-tails](check-landing-tails.cjs) |

### 周期相位、局部峰值与多段计数

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 64 | [周期相位的十六项和与接近四倍的峰值](周期相位的十六项和与接近四倍的峰值.md) | [check-band-code](check-band-code.cjs) · [check-phase-sums](check-phase-sums.cjs) |
| 65 | [六项和越过四倍与局部低谷](六项和越过四倍与局部低谷.md) | [check-six-phase](check-six-phase.cjs) |
| 66 | [共同线性递推强制周期与无锚点停留界](共同线性递推强制周期与无锚点停留界.md) | [check-recurrence-band](check-recurrence-band.cjs) |
| 67 | [多组子集和强制短周期与线性长度窗口](多组子集和强制短周期与线性长度窗口.md) | [check-shift-collisions](check-shift-collisions.cjs) |
| 68 | [正向进位与相位平移逼近九比二](正向进位与相位平移逼近九比二.md) | [check-phase-translate](check-phase-translate.cjs) · [check-six-phase](check-six-phase.cjs) · [check-band-code](check-band-code.cjs) |
| 69 | [有界整数修正的素数放大与首次穿越的高点数](有界整数修正的素数放大与首次穿越的高点数.md) | [check-local-dilation](check-local-dilation.cjs) · [check-phase-translate](check-phase-translate.cjs) |
| 70 | [奇数轨道四项保号与六倍以下的三次逼近障碍](奇数轨道四项保号与六倍以下的三次逼近障碍.md) | [check-band-code](check-band-code.cjs) · [check-odd-sign](check-odd-sign.cjs) |
| 71 | [短分母的带符号逆字与首次穿越的公因子](短分母的带符号逆字与首次穿越的公因子.md) | [check-signed-gap](check-signed-gap.cjs) |
| 72 | [逆字分块的熵界和六倍内的周期与停留](逆字分块的熵界和六倍内的周期与停留.md) | [check-block-entropy](check-block-entropy.cjs) |
| 73 | [任意固定前缀后的收缩与两倍时限的生存下界](任意固定前缀后的收缩与两倍时限的生存下界.md) | [check-prefix-shrink](check-prefix-shrink.cjs) |
| 74 | [保留进位符号的二进卷积与全局生存计数](保留进位符号的二进卷积与全局生存计数.md) | [check-signed-convolution](check-signed-convolution.cjs) |
| 75 | [任意位置的光滑公差数列与三维子空间估计](任意位置的光滑公差数列与三维子空间估计.md) | [check-signed-convolution](check-signed-convolution.cjs) · [check-lift-and-resonance](check-lift-and-resonance.cjs) |
| 76 | [逆元公差使两倍时限生存指数回到单窗熵](逆元公差使两倍时限生存指数回到单窗熵.md) | [check-lift-and-resonance](check-lift-and-resonance.cjs) |
| 77 | [四段傅里叶计数与三个检查点](四段傅里叶计数与三个检查点.md) | [check-four-moments](check-four-moments.cjs) |
| 78 | [带误差等差数列的短频率与四段计数](带误差等差数列的短频率与四段计数.md) | — |
| 79 | [三进四次矩的整数证书与四段无检查点计数](三进四次矩的整数证书与四段无检查点计数.md) | [check-triadic-energy](check-triadic-energy.cjs) · [check-mixed-energy](check-mixed-energy.cjs) · [test-triadic-sup](test-triadic-sup.cjs) |
| 80 | [相移下的三次矩与两个检查点](相移下的三次矩与两个检查点.md) | [check-mixed-energy](check-mixed-energy.cjs) |
| 81 | [奇数三项和的短进位与相近移位的差](奇数三项和的短进位与相近移位的差.md) | [check-odd-triples](check-odd-triples.cjs) |
| 82 | [三次逼近界下的近六倍峰值与有向差碰撞](三次逼近界下的近六倍峰值与有向差碰撞.md) | [check-block-entropy](check-block-entropy.cjs) · [check-zigzag-difference](check-zigzag-difference.cjs) |
| 83 | [无全局斜率的例外高度间隔与幂增长](无全局斜率的例外高度间隔与幂增长.md) | — |
| 84 | [四点碰撞的平行四边形与任意高度首次穿越](四点碰撞的平行四边形与任意高度首次穿越.md) | [check-zigzag-difference](check-zigzag-difference.cjs) · [check-parallelogram](check-parallelogram.cjs) |
| 85 | [越过四倍的奇数窗口四次矩与增长倍率](越过四倍的奇数窗口四次矩与增长倍率.md) | [check-odd-fourier](check-odd-fourier.cjs) |
| 86 | [首尾频率的混合估计与四倍以上的正比例高点](首尾频率的混合估计与四倍以上的正比例高点.md) | [check-binary-mixed](check-binary-mixed.cjs) · [audit-binary-mixed](audit-binary-mixed.cjs) |
| 87 | [任意成本商路径的正比例高点与同一步的较小前驱](任意成本商路径的正比例高点与同一步的较小前驱.md) | [check-component-windows](check-component-windows.cjs) · [check-binary-mixed](check-binary-mixed.cjs) · [audit-component-windows](audit-component-windows.cjs) |

### 周期模板、因子复杂度与逆路径

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 88 | [周期模板的分圆改进与四相秩下界](周期模板的分圆改进与四相秩下界.md) | [check-periodic-cyclotomic](check-periodic-cyclotomic.cjs) |
| 89 | [有限等差段的分圆因子与二点零六倍间隔](有限等差段的分圆因子与二点零六倍间隔.md) | [check-local-cyclotomic](check-local-cyclotomic.cjs) · [check-skew3](check-skew3.cjs) |
| 90 | [三段绝对三次矩与互异轨道的高度下界](三段绝对三次矩与互异轨道的高度下界.md) | [check-cubic-windows](check-cubic-windows.cjs) |
| 91 | [分散重复区间的覆盖率与定量块数下界](分散重复区间的覆盖率与定量块数下界.md) | [check-interval-compression](check-interval-compression.cjs) |
| 92 | [非周期参考轨道与低位重复的定量限制](非周期参考轨道与低位重复的定量限制.md) | [check-reference-intervals](check-reference-intervals.cjs) |
| 93 | [五位联合三次矩与两种轨道的几何平均](五位联合三次矩与两种轨道的几何平均.md) | [check-cubic32](check-cubic32.cjs) |
| 94 | [低因子复杂度的高度限制与超线性上极限](低因子复杂度的高度限制与超线性上极限.md) | [check-factor-height](check-factor-height.cjs) |
| 95 | [分离余子式与奇偶字复杂度的超线性下极限](分离余子式与奇偶字复杂度的超线性下极限.md) | [check-separated-minors](check-separated-minors.cjs) |
| 96 | [跨尺度定量消元与奇偶字的迭代对数增益](跨尺度定量消元与奇偶字的迭代对数增益.md) | [check-linear-factor-dictionary](check-linear-factor-dictionary.cjs) · [check-factor-height](check-factor-height.cjs) · [check-separated-minors](check-separated-minors.cjs) |
| 97 | [全深度最优的正测度与最大因子复杂度屏障](全深度最优的正测度与最大因子复杂度屏障.md) | [check-tilted-rivals](check-tilted-rivals.cjs) |
| 98 | [任意长整数前缀的全深度最优随机延拓](任意长整数前缀的全深度最优随机延拓.md) | [check-peak-extension](check-peak-extension.cjs) |

### 不变集合、旋转与误差分布

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 99 | [不变集合的高阶均匀性与三数和判据](不变集合的高阶均匀性与三数和判据.md) | [check-label-dilations](check-label-dilations.cjs) · [check-three-sum-certificates](check-three-sum-certificates.cjs) · [check-progression-target](check-progression-target.cjs) |
| 100 | [相邻同步与对数旋转的定量加法估计](相邻同步与对数旋转的定量加法估计.md) | — |
| 101 | [模三偏差积分的绝对收敛与有限缺陷的密度速率](模三偏差积分的绝对收敛与有限缺陷的密度速率.md) | [check-defect-integral](check-defect-integral.cjs) |
| 102 | [二数和判据的有限缺陷反例与整段空缺](二数和判据的有限缺陷反例与整段空缺.md) | [check-reflection-gap](check-reflection-gap.cjs) |
| 103 | [相邻异色边的临界加权判据](相邻异色边的临界加权判据.md) | [check-critical-edges](check-critical-edges.cjs) |
| 104 | [对数频率的一致消去与归一化乘积](对数频率的一致消去与归一化乘积.md) | — |
| 105 | [单个二倍区间的旋转判据与跨尺度相关](单个二倍区间的旋转判据与跨尺度相关.md) | [check-annulus-transport](check-annulus-transport.cjs) |
| 106 | [实数误差的频率转变与终点分组](实数误差的频率转变与终点分组.md) | — |
| 107 | [首次命中误差的傅里叶衰减与正规性](首次命中误差的傅里叶衰减与正规性.md) | — |
| 108 | [终点信息量的正态截断与相位预测](终点信息量的正态截断与相位预测.md) | [check-phase-information](check-phase-information.cjs) |
| 109 | [对数三角取样的时移与高斯似然](对数三角取样的时移与高斯似然.md) | — |
| 110 | [单步差的极限与周期入口的抵消](单步差的极限与周期入口的抵消.md) | [check-shift-loss](check-shift-loss.cjs) |
| 111 | [保留入圈时刻后的熵常数与合流损失](保留入圈时刻后的熵常数与合流损失.md) | [check-shift-loss](check-shift-loss.cjs) |

### 稀疏改动、祖先权重与稀有落点

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 112 | [保持入度与任意固定同余的稀疏发散对照](保持入度与任意固定同余的稀疏发散对照.md) | [check-sparse-swaps](check-sparse-swaps.cjs) |
| 113 | [稀疏删点后指定整数仍有正密度前驱](稀疏删点后指定整数仍有正密度前驱.md) | [check-sparse-swaps](check-sparse-swaps.cjs) |
| 114 | [三进密度的首次越界矩与碰撞增量极限](三进密度的首次越界矩与碰撞增量极限.md) | — |
| 115 | [普通奇目标的全时命中密度与精确平方尾](普通奇目标的全时命中密度与精确平方尾.md) | [check-critical-density-transfer](check-critical-density-transfer.cjs) |
| 116 | [乘数受限的逐点三进表与首次落点的对数改进](乘数受限的逐点三进表与首次落点的对数改进.md) | — |
| 117 | [逆树总权与最优单路径倍率之比的联合尾界](逆树总权与最优单路径倍率之比的联合尾界.md) | [check-capped-peak-window](check-capped-peak-window.cjs) |
| 118 | [普通整数两种倍率的共同幂次窗口](普通整数两种倍率的共同幂次窗口.md) | — |
| 119 | [任意大倍率处的继续分支与比值极限的无界支撑](任意大倍率处的继续分支与比值极限的无界支撑.md) | [check-restart-window](check-restart-window.cjs) |
| 120 | [高倍率目标在首次下降前的命中概率](高倍率目标在首次下降前的命中概率.md) | [check-restart-window](check-restart-window.cjs) |
| 121 | [首次落点后的稀有奇偶字与实际回升律](首次落点后的稀有奇偶字与实际回升律.md) | [check-rebound-law](check-rebound-law.cjs) |
| 122 | [回升与低处落点的分离及有限图斜率](回升与低处落点的分离及有限图斜率.md) | [check-rebound-law](check-rebound-law.cjs) |
| 123 | [有限图迟出界的必然底数与峰值界](有限图迟出界的必然底数与峰值界.md) | [check-rebound-law](check-rebound-law.cjs) |
| 124 | [低点所在分量与实际走到低点的质量差](低点所在分量与实际走到低点的质量差.md) | [check-exit-joint](check-exit-joint.cjs) |
| 125 | [截断图出口分量大小与最小元的精确联合尾](截断图出口分量大小与最小元的精确联合尾.md) | [check-exit-joint](check-exit-joint.cjs) |
| 126 | [跨高度的线性质量比较与迟失败率](跨高度的线性质量比较与迟失败率.md) | [check-exit-joint](check-exit-joint.cjs) |
| 127 | [大分量的相对质量与迟失败率的首项](大分量的相对质量与迟失败率的首项.md) | [check-relative-landing](check-relative-landing.cjs) |
| 128 | [稀有落点的用时混合与单目标同步上界](稀有落点的用时混合与单目标同步上界.md) | [check-relative-landing](check-relative-landing.cjs) |
| 129 | [极稀落点的相对渐近与带末段的逆树更新](极稀落点的相对渐近与带末段的逆树更新.md) | [check-relative-landing](check-relative-landing.cjs) |
| 130 | [提前截断三进配对与稀有事件的长前缀](提前截断三进配对与稀有事件的长前缀.md) | — |
| 131 | [任意次指数模数下的稀有目标与黑三角形分解](任意次指数模数下的稀有目标与黑三角形分解.md) | [check-truncated-mixed](check-truncated-mixed.cjs) |
| 132 | [稀有落点条件下的高峰与短段传播](稀有落点条件下的高峰与短段传播.md) | [check-truncated-mixed](check-truncated-mixed.cjs) |

### 少素因子前驱与仿射轨道

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 133 | [长连奇段上少素因子的起点与全局检验](长连奇段上少素因子的起点与全局检验.md) | [check-truncated-mixed](check-truncated-mixed.cjs) |
| 134 | [两个素数乘积的短区间平滑与后续轨道](两个素数乘积的短区间平滑与后续轨道.md) | [check-product-transfer](check-product-transfer.cjs) |
| 135 | [素数乘以一个短整数后的例外乘数界](素数乘以一个短整数后的例外乘数界.md) | [check-product-transfer](check-product-transfer.cjs) |
| 136 | [非归一化整数乘积和素数乘积的双线性消去](非归一化整数乘积和素数乘积的双线性消去.md) | [check-product-transfer](check-product-transfer.cjs) |
| 137 | [仿射双轨道的高层计数与同步时钟](仿射双轨道的高层计数与同步时钟.md) | [check-affine-clock](check-affine-clock.cjs) |
| 138 | [大三角形出口的多尺度计数与固定幂模数](大三角形出口的多尺度计数与固定幂模数.md) | [check-triangle-exit](check-triangle-exit.cjs) |
| 139 | [固定倍数轨道在临界末段的分离与同余类](固定倍数轨道在临界末段的分离与同余类.md) | [check-power-window](check-power-window.cjs) |
| 140 | [固定个素因子的长连奇前驱与有限全局检验](固定个素因子的长连奇前驱与有限全局检验.md) | [check-power-window](check-power-window.cjs) |
| 141 | [任意目标与指定长前缀的定量少素因子前驱](任意目标与指定长前缀的定量少素因子前驱.md) | [check-ancestor-classes](check-ancestor-classes.cjs) |
| 142 | [小倍率内所有前驱都含高次素因子的目标](小倍率内所有前驱都含高次素因子的目标.md) | [check-ancestor-classes](check-ancestor-classes.cjs) |
| 143 | [固定幂模数独立复核与出口的二项分散](固定幂模数独立复核与出口的二项分散.md) | [check-ancestor-classes](check-ancestor-classes.cjs) |
| 144 | [固定成本的短区间与五分之四高度的平方自由前驱](固定成本的短区间与五分之四高度的平方自由前驱.md) | [check-ancestor-classes](check-ancestor-classes.cjs) |

### 时钟、角位移与统计判据

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 145 | [实数校正坐标的逆路径解码与互奇异性](实数校正坐标的逆路径解码与互奇异性.md) | [check-real-boundary](check-real-boundary.cjs) |
| 146 | [逆时钟的强逼近与有限精度同时解码](逆时钟的强逼近与有限精度同时解码.md) | [check-inverse-clock](check-inverse-clock.cjs) · [check-real-boundary](check-real-boundary.cjs) |
| 147 | [首次到达角坐标的微观传递与独立性分界](首次到达角坐标的微观传递与独立性分界.md) | [check-clock-angle](check-clock-angle.cjs) |
| 148 | [旋转起点的时钟保序与单区间条件分布](旋转起点的时钟保序与单区间条件分布.md) | [check-clock-order](check-clock-order.cjs) · [sample-clock-holes](sample-clock-holes.cjs) |
| 149 | [多起点时钟的合流布朗极限与精确会合率](多起点时钟的合流布朗极限与精确会合率.md) | [check-clock-flow](check-clock-flow.cjs) · [check-staggered-low-bits](check-staggered-low-bits.cjs) |
| 150 | [旋转长平均的方差消失与两色极限](旋转长平均的方差消失与两色极限.md) | [check-long-rotation](check-long-rotation.cjs) |
| 151 | [任意固定等差数列与局部异色边的平方根下界](任意固定等差数列与局部异色边的平方根下界.md) | [check-local-edge-bridge](check-local-edge-bridge.cjs) |
| 152 | [无限稀疏缺陷的统一截断与统计判据的局限](无限稀疏缺陷的统一截断与统计判据的局限.md) | [check-risk-truncation](check-risk-truncation.cjs) |
| 153 | [任意角位移的相关分类与指数尺度的反正弦律](任意角位移的相关分类与指数尺度的反正弦律.md) | [check-angle-profile](check-angle-profile.cjs) |

### 移位矩阵、反射权重和等差段

| 编号 | 手稿 | 相关脚本 |
| ---: | --- | --- |
| 154 | [四相任意有限移位的秩障碍与整数赋值归约](四相任意有限移位的秩障碍与整数赋值归约.md) | [check-multishift-rank](check-multishift-rank.cjs) |
| 155 | [两列任意整数斜率的奇输入段与统一有限长度限制](两列任意整数斜率的奇输入段与统一有限长度限制.md) | [check-reflection-pairs](check-reflection-pairs.cjs) |
| 156 | [任意周期的反射权重与混合模板的统一排除](任意周期的反射权重与混合模板的统一排除.md) | [check-reflection-pairs](check-reflection-pairs.cjs) |
| 157 | [小系数辅助多项式与任意固定列数的长截距排除](小系数辅助多项式与任意固定列数的长截距排除.md)（未完成） | — |
