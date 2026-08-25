#!/usr/bin/env python3
"""Convert constrained large-scale density modes into Zel'dovich SWIFT DM ICs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("modes", type=Path); p.add_argument("output", type=Path)
    p.add_argument("--grid", type=int, default=64); p.add_argument("--box-hinv-mpc", type=float, default=400)
    p.add_argument("--h", type=float, default=0.6766); p.add_argument("--omega-m", type=float, default=0.3111)
    p.add_argument("--z-initial", type=float, default=49); args=p.parse_args()
    source=np.load(args.modes); k=source["kvec_h_mpc"]; coeff=source["delta_mode_coefficients_z49"]
    nmode=len(k); acos, asin=coeff[:nmode],coeff[nmode:]
    n=args.grid; spacing=args.box_hinv_mpc/n
    axis=(np.arange(n)+0.5)*spacing-args.box_hinv_mpc/2
    q=np.stack(np.meshgrid(axis,axis,axis,indexing="ij"),axis=-1).reshape(-1,3)
    displacement=np.zeros_like(q); delta=np.empty(len(q))
    k2=np.sum(k*k,axis=1)
    for start in range(0,len(q),4096):
        stop=min(start+4096,len(q)); phase=q[start:stop]@k.T
        c,s=np.cos(phase),np.sin(phase)
        delta[start:stop]=c@acos+s@asin
        # delta=-div(psi): cos and sin mode displacements.
        scalar=(-s*acos+c*asin)/k2
        displacement[start:stop]=scalar@k
    a=1/(1+args.z_initial); d=a  # matter-era growth, normalized D(z=0)=1
    e=np.sqrt(args.omega_m/a**3 + 1-args.omega_m); f=1.0
    coord_h=(q+d*displacement+args.box_hinv_mpc/2)%args.box_hinv_mpc
    coordinates=coord_h/args.h
    velocities=100*a*e*f*d*displacement
    box_mpc=args.box_hinv_mpc/args.h
    particle_mass=2.77536627e11*args.omega_m*args.box_hinv_mpc**3/args.h/len(q)/1e10
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with h5py.File(args.output,"w") as out:
        header=out.create_group("Header"); count=np.zeros(7,dtype=np.uint32); count[1]=len(q)
        header.attrs["BoxSize"]=box_mpc; header.attrs["Dimension"]=3; header.attrs["Flag_Entropy_ICs"]=np.array([0],np.int32)
        header.attrs["MassTable"]=np.zeros(7); header.attrs["NumFilesPerSnapshot"]=np.array([1],np.int32)
        header.attrs["NumPart_ThisFile"]=count.astype(np.uint64); header.attrs["NumPart_Total"]=count
        header.attrs["NumPart_Total_HighWord"]=np.zeros(7,np.uint32); header.attrs["Redshift"]=np.array([args.z_initial]); header.attrs["Time"]=np.array([a])
        units=out.create_group("Units"); units.attrs["Unit current in cgs (U_I)"]=1.; units.attrs["Unit length in cgs (U_L)"]=3.08567758149e24
        units.attrs["Unit mass in cgs (U_M)"]=1.98841e43; units.attrs["Unit temperature in cgs (U_T)"]=1.; units.attrs["Unit time in cgs (U_t)"]=3.08567758149e19
        dm=out.create_group("PartType1"); dm.create_dataset("Coordinates",data=coordinates); dm.create_dataset("Velocities",data=velocities)
        dm.create_dataset("Masses",data=np.full(len(q),particle_mass)); dm.create_dataset("ParticleIDs",data=np.arange(1,len(q)+1,dtype=np.uint64))
    stats={"particles":len(q),"box_mpc":box_mpc,"particle_mass_1e10_msun":particle_mass,"delta_z49_rms":float(np.std(delta)),"displacement_z0_rms_hinv_mpc":float(np.sqrt(np.mean(np.sum(displacement**2,axis=1)))),"displacement_z49_max_hinv_mpc":float(np.max(np.linalg.norm(d*displacement,axis=1))),"velocity_z49_rms_km_s":float(np.sqrt(np.mean(np.sum(velocities**2,axis=1))))}
    args.output.with_suffix(".json").write_text(json.dumps(stats,indent=2)+"\n"); print(json.dumps(stats,indent=2))

if __name__=="__main__": main()
