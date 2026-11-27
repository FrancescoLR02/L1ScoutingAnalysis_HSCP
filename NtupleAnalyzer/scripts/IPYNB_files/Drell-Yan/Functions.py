import numpy as np
import hist
from tqdm import tqdm
np.random.seed(0)
#Functions


def pT_cut(df, pT = 15, isOS = True, OScut = True):
    
    if OScut:
        mask = (df["pt1"] > pT) & (df["pt2"] > pT) & (df["isOS"] == isOS)
        return mask
    else:
        mask = (df["pt1"] > pT) & (df["pt2"] > pT)
        return mask



#####! FUNCTIONS TO CORRECT K WITH THE MISALIGNMENT LUT
import math

NSEC   = 12
NETA   = 5
ETAMAX = 0.83
LSB    = 1.25 / (1 << 13)

# DT/BMTF sector: bin k = sector k+1, centred at k*30 deg, edges at +-15, 45, ... deg

DELTA_PHI = [
    -4.121600895927393,  15.268176696901339,  16.787513577493744,
     4.406041792725551,  -8.46837104099353,  -3.180584293957883,
     6.320765159884926,  16.940575782840046,  14.18659262902967,
     0.4998920018405677, -13.971459858714335,  -17.433843353574677
]

DELTA_ETA = [
   -5.214493750819151, -1.7104149649665852, 0.8090226883473493,
    2.7723186296461275,  3.649231297455045
]

DELTA_NSTUB = [-0.527, 0.287, -0.342]



#!--------FOR MC 
SIM_DELTA_PHI = [
    -0.6656115789503491,  -0.6024211748377769,  -0.38664883470196904,
     0.02802301613413231,  -0.21031079826257004,  1.3810076416207244,
     0.926119139428978,  0.684088435972341,  0.3154056354069209,
     0.6381518398346407, 0.9539349815733138,  -0.6950778163658007]


SIM_DELTA_ETA= [
   -1.5380498657976593, -0.08751784172181956, -0.08327343890645025,
    0.9894452604402946,  0.8721101070058656
]

SIM_DELTA_NSTUB = [-0.438, 0.329, -0.109 ]

kNone, kPhi, kPhiEta, kFull = 0, 1, 2, 3

def sectorBin(phi):
    w = 2 * np.pi / NSEC
    x = np.fmod(np.asarray(phi) + 0.5 * w, 2 * np.pi)  
    x = np.where(x < 0, x + 2 * np.pi, x)
    return np.clip((x / w).astype(int), 0, NSEC - 1)

def etaBin(eta):
    b = ((np.asarray(eta) + ETAMAX) / (2 * ETAMAX) * NETA).astype(int)  
    return np.clip(b, 0, NETA - 1)

def deltaNStub(nstub, DELTA_NSTUB):
    k = np.asarray(nstub).astype(int) - 2
    ok = (k >= 0) & (k < 3)
    return np.where(ok, np.asarray(DELTA_NSTUB)[np.clip(k, 0, 2)], 0.0)

def correctK(K, phi, eta, nstub, DELTA_VEC, level=kFull):
    k = np.asarray(K, dtype=float)
    if level >= kPhi:    k = k - np.asarray(DELTA_VEC[0])[sectorBin(phi)]
    if level >= kPhiEta: k = k - np.asarray(DELTA_VEC[1])[etaBin(eta)]
    if level >= kFull:   k = k - deltaNStub(nstub, DELTA_VEC[2])
    return k

def ptLUT_corr(Kcorr, applyMaterial=True):
    FK = np.clip(np.abs(Kcorr), 3, 2047) * LSB
    if applyMaterial:
        FK = 0.8569 * FK / (1.0 + 0.1144 * FK)
    return np.clip(1 / FK, 4, 1000)



def Dimuon_InvariantMass(df, pt1ToFit, pt2ToFit, mass=0.105):
    
    pt1, pt2 =df[pt1ToFit], df[pt2ToFit]
    phi1, phi2 =df['phi1'], df['phi2']
    eta1, eta2 =df['eta1'], df['eta2']
    
    
    px1 = pt1 * np.cos(phi1)
    py1 = pt1 * np.sin(phi1)
    pz1 = pt1 * np.sinh(eta1)
    E1 = np.sqrt(px1**2 + py1**2 + pz1**2 + mass**2)

    px2 = pt2 * np.cos(phi2)
    py2 = pt2 * np.sin(phi2)
    pz2 = pt2 * np.sinh(eta2)
    E2 = np.sqrt(px2**2 + py2**2 + pz2**2 + mass**2)

    E = E1 + E2
    px = px1 + px2
    py = py1 + py2
    pz = pz1 + pz2

    return np.sqrt(np.maximum(E**2 - px**2 - py**2 - pz**2, 0))