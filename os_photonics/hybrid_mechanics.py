"""Section-averaged constrained displacements and strain optics on open guides."""
from copy import deepcopy
import json
import sys

from .hybrid_facet import np


def _array(values, shape):
    data = np.asarray(values)
    if data.shape != shape or data.dtype.kind not in "fiu" or not np.isfinite(data).all():
        raise ValueError(f"expected finite real array of shape {shape}")
    return data.astype(float)


def _tensor(law, wave, index):
    if set(law) != {"source","strain","samples"} or not isinstance(law["source"],str) or not law["source"].strip():
        raise ValueError("require source, strain and photoelastic samples")
    e = _array(law["strain"], (3,3))
    if not np.array_equal(e,e.T):
        raise ValueError("require symmetric small strain")
    samples = law["samples"]
    axis = _array([s[0] for s in samples], (len(samples),))
    if not len(axis) or axis[0]<=0 or np.any(np.diff(axis)<=0) or any(len(s)!=2 for s in samples):
        raise ValueError("increasing positive vacuum wavelengths required")
    coeff = _array([s[1] for s in samples], (len(axis),6,6))
    if not axis[0] <= wave <= axis[-1]:
        return None
    i = int(np.searchsorted(axis,wave))
    p = coeff[i]
    if axis[i]!=wave:
        p = coeff[i-1]+(p-coeff[i-1])*((wave-axis[i-1])/(axis[i]-axis[i-1]))
    xx,yy,zz,yz,xz,xy = p @ [*e.diagonal(),2*e[1,2],2*e[0,2],2*e[0,1]]
    change = np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
    b = np.eye(3)/index**2+change
    if np.linalg.eigvalsh(b)[0]<=0:
        raise ValueError("require positive strained impermeability")
    eps = np.linalg.inv(b)
    return dict(source=law["source"],strain=law["strain"],coefficients=p.tolist(),
                delta_B=change.tolist(),epsilon_lossless=eps.tolist())


def resolve(parameters, wave, evidence):
    """Evaluate after dispersion. Preserve the original laws for thermal return."""
    layers = []
    for i,layer in enumerate(parameters["layers"]):
        item = dict(layer)
        layers.append(item)
        if "photoelastic" not in item:
            continue
        guide = item["guide"]
        law = item.pop("photoelastic")
        if "column_index" in item:
            from .hybrid_facet import _inside
            width = item["shape"][0]+2*item.get("padding",[0,0])[0]
            strains = item.pop("column_strain",None)
            law = dict(law)
            core_laws = law.pop("core_laws",None)
            clad_laws = law.pop("clad_laws",None)
            if clad_laws is not None and core_laws is None:
                raise ValueError("clad_laws requires core_laws")
            if core_laws is not None and (law or strains is not None):
                raise ValueError("core_laws supplies complete occupied column laws")
            clad = law.pop("clad",None)
            if clad is not None:
                clad = dict(clad)
                other = clad.pop("strains")
            j = m = 0
            tensors = []
            for k,value in enumerate(item["column_index"]):
                core = _inside(item,k%width,k//width)
                if core:
                    if strains is not None and j>=len(strains):
                        raise ValueError("one strain per occupied column")
                    if core_laws is not None:
                        if j>=len(core_laws):
                            raise ValueError("one law per occupied column")
                        local = core_laws[j]
                    else:
                        local = law if strains is None else dict(law,strain=strains[j])
                    j += 1
                elif clad_laws is not None:
                    if m>=len(clad_laws):
                        raise ValueError("one law or null per cladding column")
                    local = clad_laws[m]
                    m += 1
                    if local is None:
                        tensors.append(None)
                        continue
                elif clad is None:
                    tensors.append(None)
                    continue
                else:
                    if m>=len(other):
                        raise ValueError("one strain per cladding column")
                    local = dict(clad,strain=other[m])
                    m += 1
                tensor = _tensor(local,wave,value[0])
                if tensor is None:
                    return None
                evidence.append(dict(layer=i,column=k,field="photoelastic" if core else "clad_photoelastic",
                                     sample=tensor))
                tensors.append(tensor["epsilon_lossless"])
            if core_laws is not None and j!=len(core_laws):
                raise ValueError("one law per occupied column")
            if clad_laws is not None and m!=len(clad_laws):
                raise ValueError("one law or null per cladding column")
            if clad is not None and m!=len(other):
                raise ValueError("one strain per cladding column")
            if strains is not None and len(strains)!=j:
                raise ValueError("one strain per occupied column")
            item["column_epsilon"] = tensors
            continue
        tensor = _tensor(law,wave,guide["n_core"])
        if tensor is None:
            return None
        evidence.append(dict(layer=i,field="photoelastic",sample=tensor))
        item["guide"] = dict(guide,epsilon_lossless=tensor["epsilon_lossless"])
    return dict(parameters,layers=layers)


def solve(*, band, sections):
    """Move rectangular section faces in their local frame. Bench inlet z is fixed."""
    from .hybrid_band import solve as scatter
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    request = deepcopy(band)
    layers = request["parameters"]["layers"]
    if not layers or len(layers)!=len(sections):
        raise ValueError("one mechanics record per finite section")
    exit_m = 0.
    fields = []
    for i,(layer,record) in enumerate(zip(layers,sections)):
        if set(record)-{"spin_rad","column_strain","vertices_nm","faces_nm"}!={"face_m","photoelastic"} or "photoelastic" in layer:
            raise ValueError("supply face_m and photoelastic once")
        face = _array(record["face_m"],(3,2))
        if face[2,0]!=exit_m:
            raise ValueError("require fixed inlet and shared axial displacement")
        exit_m = face[2,1]
        guide = layer["guide"]
        theta = guide.get("angle_rad",0)
        c,s = np.cos(theta),np.sin(theta)
        shift = np.array([[c,-s],[s,c]]) @ face[:2].mean(axis=1)*1e9
        center = np.asarray(guide.get("center_nm",[0,0]))+shift
        spans = np.array([*guide["core_nm"],layer["length_nm"]])
        delta = (face[:,1]-face[:,0])*1e9
        moved = spans+delta
        if np.min(moved)<=0:
            raise ValueError("nonpositive deformed section")
        layer.update(guide=dict(guide,center_nm=center.tolist(),core_nm=moved[:2].tolist()),
                     length_nm=float(moved[2]),photoelastic=deepcopy(record["photoelastic"]))
        for name in ("vertices_nm","faces_nm"):
            if name in record:
                layer[name] = deepcopy(record[name])
        if "column_strain" in record:
            if "column_index" not in layer:
                raise ValueError("column_strain requires column_index")
            layer["column_strain"] = record["column_strain"]
        if "spin_rad" in record:
            spin = float(_array(record["spin_rad"],()))
            layer["guide"]["angle_rad"] = theta+spin
        fields.append(dict(index=i,face_m=record["face_m"],normal_extension=(delta/spans).tolist(),
                           center_nm=center.tolist(),spans_nm=moved.tolist(),strain=record["photoelastic"]["strain"]))
        if "spin_rad" in record:
            fields[-1].update(spin_rad=spin,angle_rad=theta+spin)
    result = scatter(**request)
    result["mechanics"] = dict(frame="bench",reference=band["parameters"],sections=fields)
    return result


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
