"""Illustrate minimum sampled pBpA conformers in their actual scoring environment."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from ncaa_site_rec.features.chemistry import load_pbf_template, atom_names, PBPA_SIDECHAIN
from ncaa_site_rec.features.pbpa import sample_pbpa, place_pbpa, OVERLAP_RADII
from ncaa_site_rec.features.pazf import get_target_backbone, get_environment_atoms, compute_vdw_overlap_matrix
from ncaa_site_rec.io.structure import pdb_to_atom_table

# Both were fixed in the pre-score six-site cohort; chosen for packing/exposure contrast.
SITES = ((25,"Y25: RSA 0.117, packing 16"), (162,"K162: RSA 0.711, packing 4"))


def draw(pdb: Path, run_dir: Path, output: Path) -> dict:
    record = json.loads((run_dir/"run.json").read_text())
    if hashlib.sha256(pdb.read_bytes()).hexdigest() != record["inputs"]["1L63"]["sha256"]:
        raise ValueError("1L63 input changed")
    if output.exists():
        raise FileExistsError("Use a new figure directory")
    output.mkdir(parents=True)
    atoms = pdb_to_atom_table(pdb)
    mol = load_pbf_template()
    lookup = atom_names(mol)
    side_indices = [lookup[n] for n in PBPA_SIDECHAIN]
    side_elements = [mol.GetAtomWithIdx(i).GetSymbol() for i in side_indices]
    frames = {resolution:pd.read_csv(run_dir/f"1l63_{resolution}.csv",keep_default_na=False) for resolution in ("coarse","fine")}
    fig = plt.figure(figsize=(13,11))
    descriptions=[]
    for row,(number,description) in enumerate(SITES):
        n,ca,c = get_target_backbone(atoms,"A",number,"")
        env = get_environment_atoms(atoms,"A",number,"")
        env = env.loc[~env.element.astype(str).str.upper().isin(["H","D"])].reset_index(drop=True)
        env_xyz=env[["x","y","z"]].to_numpy()
        views=[]
        for resolution in ("coarse","fine"):
            result=frames[resolution].loc[frames[resolution].residue_number.eq(number)&frames[resolution].insertion_code.eq("")].iloc[0]
            conf=next(c for c in sample_pbpa(resolution).conformers if c.id==result.best_conformer_id)
            placed=place_pbpa(mol,conf.coordinates,n,ca,c)
            side=placed[side_indices]
            distances=np.linalg.norm(side[:,None]-env_xyz[None,:],axis=2)
            overlaps=compute_vdw_overlap_matrix(distances,side_elements,env.element.tolist())
            bonded=(env.chain.eq("A")&env.residue_number.eq(number)&env.insertion_code.eq("")&env.atom_name.isin(["N","C"])).to_numpy()
            overlaps[PBPA_SIDECHAIN.index("CB"),bonded]=0
            score=float(np.sum(overlaps**2))
            if abs(score-float(result.min_steric_score))>1e-10:
                raise ValueError("Illustrated geometry does not reproduce the recorded score")
            views.append((resolution,result,conf,side,distances,overlaps,score))
        # One common displayed environment per site, selected from actual scored atoms.
        local=np.any(np.vstack([v[4] for v in views])<=4.5,axis=0)
        local_ids=np.flatnonzero(local)
        all_points=np.vstack([env_xyz[local],*[v[3] for v in views],n,ca,c])-ca
        lower,upper=all_points.min(axis=0),all_points.max(axis=0)
        center=(lower+upper)/2
        radius=float(np.max(upper-lower)/2+.6)
        for column,(resolution,result,conf,side,distances,overlaps,score) in enumerate(views):
            if abs(score-float(result.min_steric_score))>1e-10:
                raise ValueError("Panel label does not match the recorded score")
            ax=fig.add_subplot(2,2,2*row+column+1,projection="3d")
            ax.set_proj_type("ortho")
            ex=env_xyz-ca
            # Display-only bonds, inferred by covalent proximity; never used by scoring.
            covalent={"C":.76,"N":.71,"O":.66,"S":1.05}
            for offset,i in enumerate(local_ids):
                a=env.iloc[i]
                for j in local_ids[offset+1:]:
                    b=env.iloc[j]
                    same=(a.chain,a.residue_number,a.insertion_code)==(b.chain,b.residue_number,b.insertion_code)
                    peptide=(a.chain==b.chain and {a.atom_name,b.atom_name}=={"C","N"})
                    d=np.linalg.norm(ex[i]-ex[j])
                    limit=covalent.get(a.element,.7)+covalent.get(b.element,.7)+.25
                    if (same or peptide) and .7<d<limit:
                        ax.plot(*np.array([ex[i],ex[j]]).T,color="#888888",alpha=.45,lw=.9)
            ax.scatter(*ex[local].T,s=5,color="#888888",alpha=.5,depthshade=False)
            side_local=side-ca
            for bond in mol.GetBonds():
                names=[mol.GetAtomWithIdx(i).GetProp("ccd_atom_id") for i in (bond.GetBeginAtomIdx(),bond.GetEndAtomIdx())]
                if all(name in PBPA_SIDECHAIN for name in names):
                    points=side_local[[PBPA_SIDECHAIN.index(name) for name in names]]
                    ax.plot(*points.T,color="#087f8c",lw=2.5)
            colors=["#bc3030" if e=="O" else "#087f8c" for e in side_elements]
            ax.scatter(*side_local.T,s=18,c=colors,depthshade=False)
            ax.scatter(0,0,0,s=18,color="black")
            ax.text(0,0,0," CA",fontsize=7)
            contacts=[]
            order=np.argsort(overlaps.ravel())[::-1]
            for flat in order:
                i,j=np.unravel_index(flat,overlaps.shape)
                if overlaps[i,j]<=0 or len(contacts)==3:
                    break
                atom=env.iloc[j]
                label=f'{atom.chain}:{atom.residue_number}{atom.insertion_code}:{atom.atom_name}'
                ax.plot(*np.array([side_local[i],ex[j]]).T,color="#bb3333",ls="--",lw=1.1)
                contacts.append({"sidechain_atom":PBPA_SIDECHAIN[i],"environment_atom":label,
                                 "distance_A":float(distances[i,j]),"overlap_A":float(overlaps[i,j])})
            text="\n".join(f'{x["sidechain_atom"]} - {x["environment_atom"]}: {x["distance_A"]:.2f} A' for x in contacts)
            ax.text2D(.02,.94,text,transform=ax.transAxes,fontsize=7,color="#9a2222",va="top",
                      bbox={"facecolor":"white","alpha":.85,"edgecolor":"none","pad":2})
            for axis,label in zip((ax.set_xlim,ax.set_ylim,ax.set_zlim),range(3)):
                axis(center[label]-radius,center[label]+radius)
            ax.set_box_aspect((1,1,1)); ax.view_init(elev=25,azim=-65)
            ax.set_xlabel("x (A)",fontsize=7,labelpad=-2); ax.set_ylabel("y (A)",fontsize=7,labelpad=-2); ax.set_zlabel("z (A)",fontsize=7,labelpad=-2)
            ax.tick_params(labelsize=6,pad=0)
            ax.set_title(f'{description}\n{resolution}: {conf.id}; overlap {score:.4f} A^2',fontsize=9)
            descriptions.append({"site":f"A:{number}","resolution":resolution,"conformer_id":conf.id,
                                 "minimum_overlap_A2":score,"angles_deg":dict(zip(("chi1","chi2","tau1","tau2"),conf.angles)),
                                 "displayed_environment_atoms":int(local.sum()),"complete_environment_atoms":len(env),"shown_overlap_contacts":contacts})
    fig.suptitle("1L63 pBpA: minimum sampled conformers in the actual protein scoring environment",fontsize=12,y=.99)
    fig.legend(handles=[Line2D([0],[0],color="#087f8c",lw=3,label="pBpA sidechain"),
                        Line2D([0],[0],color="#888888",lw=2,label="actual local scoring environment"),
                        Line2D([0],[0],color="#bb3333",ls="--",label="largest included vdW overlaps")],loc="upper center",bbox_to_anchor=(.5,.96),ncol=3,fontsize=9)
    fig.text(.5,.025,"Same coordinates, camera and limits within each site; environment subset within 4.5 A of either sidechain.\n"
             "Target WT sidechain removed. CA is an unscored anchor. Gray bonds are display-only proximity inferences.\n"
             "No protein relaxation. These are sampled minima, not predictions of real conformations. Source: RCSB PDB 1L63.",ha="center",fontsize=8)
    fig.subplots_adjust(top=.88,bottom=.12,hspace=.27,wspace=.05)
    fig.savefig(output/"local_environment.png",dpi=160)
    plt.close(fig)
    manifest={"pdb_sha256":record["inputs"]["1L63"]["sha256"],"selection":"two positions from the pre-score six-site cohort, contrasting exposure/packing",
              "matplotlib":matplotlib.__version__,"renderer_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "figure_sha256":hashlib.sha256((output/"local_environment.png").read_bytes()).hexdigest(),"views":descriptions}
    (output/"geometry.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return manifest


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb",type=Path,default=Path("data/raw/1L63.pdb"))
    parser.add_argument("--run-dir",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(draw(args.pdb,args.run_dir,args.output)))
