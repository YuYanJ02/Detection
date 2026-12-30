"""Sensor and exposure model for J2000 input states."""
import os,sys,json
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.stats import norm
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'code_py'))
from observation_model import snr_inputs,ARCSEC_TO_RAD as RAD,OBSERVATION_CONFIG as obs
from orbit_fourier_validation import image_plane_motion
from sensor_config import SENSOR_CONFIG as sensor
E=10.; DEAD=obs['readout_dead_time_s']; DT=E+DEAD
BUDGETS=[600,1800,3600]; M=obs['reference_magnitude_v']
_,RATE,P=snr_inputs(); P/=RAD
opt=sensor['optics'];det=sensor['detector'];pt=sensor['pointing']
assert opt['psf_fwhm_major_arcsec']==opt['psf_fwhm_minor_arcsec'] and pt['jitter_sigma_x_arcsec']==pt['jitter_sigma_y_arcsec'] and pt['jitter_correlation_xy']==0
assert det['width_pixels']==det['height_pixels'] and DT==11 and M==18
FOV=(det['width_pixels']/2-16)*P
THRESH=norm.isf(.02/(det['width_pixels']*det['height_pixels']*256**2))
S=(opt['psf_fwhm_major_arcsec']**2/(8*np.log(2))+pt['jitter_sigma_x_arcsec']**2)
V=S+P**2/12
FWHM=np.sqrt(8*np.log(2)*V)
VAR=(sensor['background']['electron_rate_per_s_pixel']+det['dark_current_e_per_s_pixel'])*E+det['read_noise_e']**2
def basis(x):
    """构造与视线方向垂直的右手二维切平面基（像面 x、y 轴）。

    参数：
      x : 视线向量（相对位置），形状 (..., 3)。
    返回：
      形状 (..., 3, 3) 的正交矩阵，三列为 [u, v, d]，其中 d=x/|x|，
      u 为参考方向叉乘 d 后归一化，v=d×u。
      前两列 u、v 构成像面坐标轴，d 为视线方向。

    关键语法：
      * np.where((abs(d[...,2])<.99)[...,None], [0,0,1], [1,0,0])：当视线接近
        z 轴极点时改用 x 轴作参考，避免叉乘退化；
      * 末尾 stack(..., axis=-2) 把三个基向量沿倒数第二维堆成矩阵；
      * /=np.linalg.norm(...,keepdims=True) 为按行归一化。
    """
    d=x/np.linalg.norm(x,axis=-1,keepdims=True)
    u=np.cross(np.where((abs(d[...,2])<.99)[...,None],[0,0,1],[1,0,0]),d)
    u/=np.linalg.norm(u,axis=-1,keepdims=True)
    return np.stack([u,np.cross(d,u),d],axis=-2)
def params(w,a):
    """由角速度、角加速度计算闭式 SNR 模型的三个参数 (k, single, loss)。

    参数：
      w : 像面角速度，形状 (..., 2)，单位 arcsec/s。
      a : 像面角加速度，形状 (..., 2)，单位 arcsec/s²。
    返回：
      k     : 曲率指标 κ=αᵀΣ⁻¹α，单位 s^-4（论文式 17 的等价闭式）；
      single: 单帧匹配滤波 SNR ρ1（论文式 8）；
      loss  : 整数取整导致的平均失配损失 p²/48·tr(Σ⁻¹)（论文式 18 第二项）。

    公式：
      v2 = V + |w|²E²/12，即沿拖尾方向的有效协方差特征值；
      Σ = V·I + E²/12·w wᵀ，其特征值为 V 与 v2，故
      κ = |a|²/V - (E²/12)(w·a)²/(V·v2)（Sherman-Morrison 等价形式）；
      detΣ = V·v2，ρ1 = RATE·E·P / sqrt(4π·VAR·sqrt(V·v2))；
      tr(Σ⁻¹) = 1/V + 1/v2。
    关键语法：w*w).sum(-1) 对最后一维求平方和；np.sqrt 与数组逐元素运算。
    """
    v2=V+(w*w).sum(-1)*E**2/12
    k=((a*a).sum(-1)-E**2/12*(w*a).sum(-1)**2/v2)/V
    single=RATE*E*P/np.sqrt(4*np.pi*VAR*np.sqrt(V*v2))
    loss=P**2/48*(1/V+1/v2)
    return k,single,loss
def times(w,a):
    """返回未受观测约束时的两个特征积累时间（秒）。

    参数：
      w, a : 同 params。
    返回：
      (T_peak, T_Li)：
        T_peak = (360/κ)^(1/4)：闭式 SNR 峰值对应的积分时间（论文式 22，连续近似）；
        T_Li   = sqrt(12·FWHM/|a|)：Li et al. (2026) 几何位移极限（论文式 28），
                 FWHM 是静态有效 PSF 的 2√(2ln2)√V（arcsec）。

    注意：T_Li 判断的是轨迹相对直线的最大位移达到一个 FWHM 的时间，
      它只回答“何时需要二阶运动模型”，不等于 SNR 峰值时间。
    关键语法：np.linalg.norm(a, axis=-1) 计算向量模长；幂 **.25 为四次方根。
    """
    k=params(w,a)[0]
    return (360/k)**.25,np.sqrt(12*FWHM/np.linalg.norm(a,axis=-1))
def score(par,n):
    """给定模型参数与帧数 N，计算 CF-IPSA 预测的窗口 SNR（论文式 26）。

    参数：
      par : params() 返回的 (k, single, loss)。
      n   : 帧数 N（整数或数组）。
    返回：
      预测 SNR ρ_sel(N)=ρ1·sqrt(N)·exp(-loss·[N>1]-κ[(N-1)Δ]^4/2880)。

    关键语法：loss*(n>1) 中布尔掩码自动转成 0/1，N=1 时不加取整损失；
      sqrt(n) 与指数项逐元素计算，支持 n 为数组或标量。
    """
    k,single,loss=par
    return single*np.sqrt(n)*np.exp(-loss*(n>1)-k*((n-1)*DT)**4/2880)
def cf_count(par,cap):
    """在给定可观测上限 cap 内，按闭式评分选出最优帧数 N。

    参数：
      par : (k, single, loss)。
      cap : 最大可行帧数（数组或标量）。
    返回：
      最优帧数数组 N（整数）。

    算法（论文式 25 附近）：
      1. N0 = min(cap, 1+floor(T_peak/Δ))，其中 T_peak=(360/k)^(1/4)；
      2. 只测试 N=1（单帧不取整）、N0-1、N0、N0+1（并夹在 [1,cap] 内）；
      3. 用 score 选最大者。这样避免遍历所有窗口，是 CF-IPSA 提速 3000 倍的关键。

    关键语法：
      * np.stack([...], axis=0) 把四个候选帧数（每个形状与 lo 相同）堆成 (4,...)；
      * np.take_along_axis(ns, np.argmax(score(par,ns),axis=0,keepdims=True), axis=0)
        按每个样本的 argmax 索引取出最优候选（批量束选择）。
    """
    peak=(360/par[0])**.25
    lo=np.minimum(cap,1+np.floor(peak/DT).astype(int))
    # Choose adjacent integers by the analytical model only, including one frame.
    ns=np.stack([np.ones_like(lo),np.maximum(1,lo-1),lo,np.minimum(lo+1,cap)])
    return np.take_along_axis(ns,np.argmax(score(par,ns),axis=0,keepdims=True),axis=0)[0]

STATIC='CF-IPSA (static PSF)'
METHODS=('Li',STATIC,'CF-IPSA')
def counts(w,a,limit,*,ablation=False):
    """同时计算 Li 几何准则、CF-IPSA(static PSF) 与 CF-IPSA 三种策略的选窗帧数。

    参数：
      w, a  : 角速度、角加速度（arcsec/s、arcsec/s²），形状 (N,2)。
      limit : 每个观测相位的允许占用时间上限（s），通常是 min(遮挡/视场上限 cap_s, 预算 W)。
      ablation : True 时额外计算 static-PSF 消融方法（选窗时把 ω 置零，即忽略曝光拖尾）。
    返回：
      字典 {'Li': N_li, 'CF-IPSA (static PSF)': N_static, 'CF-IPSA': N_cf}，均为整数帧数数组。

    规则：
      cap = floor((limit+DEAD)/DT)：从可用时间到最大帧数的换算（式 24），加回读出死区
            因为 n 帧总占用时间为 n·DT-DEAD（最后一帧无后继读出）；
      Li 策略：N = min(cap, 1+floor(T_Li/DT))；
      static 消融：只把 w 置零后重新按 CF-IPSA 评分选窗，不改变曝光积分或参考曲线；
      CF-IPSA：用真实 w,a 调用 cf_count。
    关键语法：np.floor(...).astype(int) 取整；assert np.all(cap>=1) 确保每相位至少一帧。
    """
    cap=np.floor((np.asarray(limit)+DEAD)/DT).astype(int)
    assert np.all(cap>=1)
    _,li=times(w,a)
    selected={'Li':np.minimum(cap,1+np.floor(li/DT).astype(int))}
    if ablation:
        selected[STATIC]=cf_count(params(np.zeros_like(w),a),cap)
    selected['CF-IPSA']=cf_count(params(w,a),cap)
    return selected
def mag(snr):
    """把 SNR 换算为极限星等（论文式 27）。

    参数：
      snr : 预测或实测的匹配滤波 SNR（标量或数组）。
    返回：
      m_lim = M + 2.5·log10(snr/THRESH)，M=18 为参考星等。

    关键语法：np.log10 支持数组；THRESH 由虚警预算 0.02 均分到全部像元与
      256×256 试探速度网格后取单侧正态分位数得到（表 3 注，约 7.68，代码用未舍入值）。
    """
    return M+2.5*np.log10(snr/THRESH)

