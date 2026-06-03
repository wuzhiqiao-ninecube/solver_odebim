# TBA (Two Bit Adding Unit) 右端函数不光滑性分析与光滑化方案

## 1. 问题概述

TBA 是一个 350 维的 index-1 DAE，描述两位加法器电路。其器件模型基于 Shichman-Hodges MOSFET 模型，包含多个分段定义的函数。

## 2. 不光滑点定位

对所有器件模型函数逐一分析分支边界处的连续性和可微性：

### 2.1 GDSP / GDSM（MOSFET 漏极电流，三区域模型）

```
Region 1 (cutoff):     g = 0                                    当 VGS-VTE ≤ 0
Region 2 (saturation): g = -β(VGS-VTE)²(1+δ·VDS)               当 0 < VGS-VTE ≤ VDS
Region 3 (linear):     g = -β·VDS·(2(VGS-VTE)-VDS)·(1+δ·VDS)   当 VDS < VGS-VTE
```

**边界 1：VGS - VTE = 0（cutoff ↔ saturation）**
- 值：两侧均为 0 ✓
- 导数 ∂g/∂(VGS)：cutoff 侧 = 0，saturation 侧 = -2β(VGS-VTE)(1+δ·VDS) → 0
- **结论：C1 连续** ✅ 无需处理

**边界 2：VGS - VTE = VDS（saturation ↔ linear）**
- 值：两侧均为 -β·VDS²·(1+δ·VDS) ✓
- 导数 ∂g/∂(VGS)：两侧均为 -2β·VDS·(1+δ·VDS)
- **结论：C1 连续** ✅ 无需处理

### 2.2 IDS_func 在 VDS = 0 处 ⚠️

IDS 函数在 VDS = 0 处切换 GDSP（VDS>0）和 GDSM（VDS<0）：

- 值：两侧极限均为 0 ✓
- 导数 ∂(IDS)/∂(VDS)：
  - 从右侧（GDSP，linear 区）：$\lim_{VDS \to 0^+} = -2\beta(V_{GS}-V_{TE})$
  - 从左侧（GDSM，linear 区）：$\lim_{VDS \to 0^-} = -2\beta(V_{GD}-V_{TE})$
  - 一般情况下 $V_{GS} \neq V_{GD}$，因此 **导数不连续**

**结论：C0 但非 C1** ❌ 需要光滑化

### 2.3 IBS_func / IBD_func 在 V = 0 处 ⚠️

```matlab
if VBS <= 0
    ibs = -CURIS * (exp(VBS/VTH) - 1);   % 指数二极管模型
else
    ibs = 0;                               % 正向截止
end
```

- 值：V=0 时两侧均为 0 ✓
- 导数：
  - V ≤ 0 侧：$\frac{d}{dV} = -\frac{I_S}{V_{TH}} \cdot e^{V/V_{TH}}\big|_{V=0} = -\frac{I_S}{V_{TH}}$
  - V > 0 侧：$\frac{d}{dV} = 0$
- 导数跳变量：$\Delta = I_S / V_{TH}$

**结论：C0 但非 C1** ❌ 需要光滑化

### 2.4 CBDBS_func 在 V = 0 处

```matlab
if V <= 0
    c = CBD / sqrt(1 - V/PHIB);     % 反偏电容
else
    c = CBD * (1 + V/(2*PHIB));      % 正偏线性近似
end
```

- 值：V=0 时两侧均为 CBD ✓
- 导数：两侧均为 CBD/(2·PHIB) ✓

**结论：C1 连续** ✅ 无需处理（这个分段本身就是为了光滑匹配设计的）

### 2.5 PULSE_func（输入脉冲）

梯形脉冲在斜率跳变点不可微，但已通过**分段积分**（在 64 个不连续时刻重启求解器）处理。

**结论：已处理** ✅

## 3. 总结

| 函数 | 不光滑位置 | 类型 | 需要处理 |
|------|-----------|------|:--------:|
| GDSP/GDSM 内部边界 | VGS-VTE=0, VGS-VTE=VDS | C1 连续 | ❌ |
| IDS_func | VDS = 0 | C0, not C1 | ✅ |
| IBS_func | VBS = 0 | C0, not C1 | ✅ |
| IBD_func | VBD = 0 | C0, not C1 | ✅ |
| CBDBS_func | V = 0 | C1 连续 | ❌ |
| PULSE_func | 时间跳变点 | 已分段处理 | ❌ |

## 4. 光滑化方案

### 4.1 IBS / IBD 的光滑化

**原始函数（以 IBS 为例）：**

$$I_{BS}(V) = \begin{cases} -I_S(e^{V/V_{TH}} - 1) & V \leq 0 \\ 0 & V > 0 \end{cases}$$

**问题：** 在 V=0 处导数从 $-I_S/V_{TH}$ 跳到 0。

**光滑化方案：** 使用 softplus 构造一个在 V=0 附近平滑过渡的版本：

$$I_{BS}^{smooth}(V) = -I_S(e^{V/V_{TH}} - 1) \cdot \sigma(-V, \varepsilon)$$

其中 $\sigma(x, \varepsilon) = 1/(1+e^{-x/\varepsilon})$ 是 sigmoid 函数。

当 V << 0 时，$\sigma(-V, \varepsilon) \approx 1$，恢复原始指数模型；
当 V >> 0 时，$\sigma(-V, \varepsilon) \approx 0$，函数趋于 0。

```matlab
function ibs = IBS_smooth(VBS, EPS)
    sig = 1 / (1 + exp(VBS / EPS));  % sigmoid(-VBS/EPS) = sigmoid at V=0
    ibs = -CURIS * (exp(VBS/VTH) - 1) * sig;
end
```

**参数选择：** $\varepsilon \sim 0.01 \cdot V_{TH} \approx 0.26$（热电压的 1%），过渡带约 0.5V。

### 4.2 IDS 在 VDS = 0 处的光滑化

**原始结构：**
```
VDS > 0: IDS = GDSP(VDS, VGS, VBS)
VDS = 0: IDS = 0
VDS < 0: IDS = GDSM(VDS, VGD, VBD)
```

**问题：** GDSP 和 GDSM 在 VDS→0 时值都趋于 0，但对 VDS 的导数不同。

**光滑化方案：** 用 sigmoid 混合两个分支：

$$I_{DS}^{smooth} = \sigma(V_{DS}, \varepsilon) \cdot G_{DSP}(|V_{DS}|, V_{GS}, V_{BS}) + (1-\sigma(V_{DS}, \varepsilon)) \cdot G_{DSM}(-|V_{DS}|, V_{GD}, V_{BD})$$

但更简洁的做法是利用物理对称性。注意到 GDSP 和 GDSM 本质上是同一个函数从不同方向看（source/drain 互换），可以用一个统一的光滑公式：

```matlab
function ids = IDS_smooth(NED, VDS, VGS, VBS, VGD, VBD, EPS)
    sig = 1 / (1 + exp(-VDS / EPS));  % sigmoid: 1 when VDS>>0, 0 when VDS<<0
    % 两侧都用正的 |VDS| 来计算，避免 VDS=0 的奇异性
    VDS_pos = softplus(VDS, EPS);    % ≈ VDS when VDS>0, ≈ 0 when VDS<0
    VDS_neg = softplus(-VDS, EPS);   % ≈ -VDS when VDS<0, ≈ 0 when VDS>0
    
    gp = GDSP_internal(NED, VDS_pos, VGS, VBS);  % 正向电流
    gm = GDSM_internal(NED, -VDS_neg, VGD, VBD); % 反向电流
    
    ids = sig * gp + (1 - sig) * gm;
end
```

**参数选择：** $\varepsilon \sim 0.01$（相对于典型 VDS 变化量级 ~1-5V）。

### 4.3 光滑化参数建议

| 函数 | 参数 ε | 依据 |
|------|--------|------|
| IBS/IBD | 0.1 ~ 0.5 | VTH = 25.85，取其 ~1% |
| IDS (VDS=0) | 0.01 ~ 0.1 | 典型 VDS 量级 ~1V，取 1% |

### 4.4 对 GCN（电荷函数）的影响

GCN 中使用了 CBDBS_func，该函数已经是 C1 连续的，**无需修改**。

GCN 本身不包含 IDS、IBS、IBD 调用（这些只出现在 FCN 中），所以代数约束部分 `f(176:350) = y(1:175) - GCN(x)` 是光滑的。

**不光滑性仅存在于微分方程部分 `f(1:175) = FCN(t, x)`。**

## 5. 实现要点

1. **只需修改 3 个函数：** `IDS_func`、`IBS_func`、`IBD_func`
2. **GCN 和 CBDBS 不需要改动**
3. **分段积分仍然需要保留**（处理 PULSE 的时间不连续）
4. **Jacobian 自动一致**（ode15s 使用数值差分 Jacobian，光滑化后差分更准确）
5. **验证方式：** 对比光滑化前后的总步数和参考解精度

## 6. 与 Pump 案例的对比

| 特征 | Pump (电荷泵) | TBA (两位加法器) |
|------|--------------|-----------------|
| 维度 | 9 | 350 |
| 不光滑来源 | 电荷函数 QG/QS/QD | 电流函数 IDS/IBS/IBD |
| 不光滑点数量 | 每步 ~3 个函数 × 2 个边界 | 每步 ~100+ 个晶体管 × 1-2 个边界 |
| 光滑化难度 | 中等（需改 Jacobian） | 较低（数值 Jacobian，只改 3 个函数） |
| 预期收益 | 显著（高指标 DAE） | 中等（index-1，但晶体管数量多） |
