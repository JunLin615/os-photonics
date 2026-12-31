"""Clip linear tetrahedra to a rotated guide box in normalized local coordinates."""
from itertools import combinations
from .hybrid_facet import np


def intersect(local, motion, spans, axes, *, mean_motion=False):
    """Return volume, face areas and displacement integrals for a convex intersection."""
    from scipy.spatial import ConvexHull
    # Clip in [-1/2,1/2]^3. Each vertex has at least three active planes.
    v = local/spans
    if np.any(v.min(axis=0)>=.5) or np.any(v.max(axis=0)<=-.5):
        return None
    affine = np.linalg.inv(np.column_stack((v,np.ones(4))))
    normal = np.vstack((np.eye(3),-np.eye(3),-affine[:3].T))
    offset = np.r_[np.full(6,.5),affine[3]]
    norm = np.linalg.norm(normal,axis=1)
    normal /= norm[:,None]
    offset /= norm
    triples = np.array(list(combinations(range(10),3)))
    triples = triples[abs(np.linalg.det(normal[triples]))>1e-13]
    vertices = np.linalg.solve(normal[triples],offset[triples][...,None])[...,0]
    vertices = vertices[(vertices @ normal.T <= offset+1e-12).all(axis=1)]
    if len(vertices)<4 or np.linalg.matrix_rank(vertices-vertices[0],tol=1e-12)<3:
        return None
    hull = ConvexHull(vertices)
    areas = np.zeros((3,2))
    offsets = np.zeros_like(areas)
    displacement = np.column_stack((vertices,np.ones(len(vertices)))) @ affine @ motion @ axes
    if mean_motion:
        # Partition into pyramids about a common interior point. For linear
        # displacement, each pyramid's mean is its four-vertex average.
        anchor = vertices.mean(axis=0)
        triangles = hull.simplices
        weights = abs(np.linalg.det(vertices[triangles]-anchor))
        averages = (displacement[triangles].sum(axis=1)+displacement.mean(axis=0))/4
        return hull.volume*spans.prod(),np.average(averages,axis=0,weights=weights)
    for triangle in hull.simplices:
        corners = vertices[triangle]
        hits = np.argwhere(np.all(abs(corners[:,:,None]-np.array([-.5,.5]))<1e-12,axis=0))
        if len(hits)==1:
            axis,end = hits[0]
            a,b,c = corners*spans
            area = np.linalg.norm(np.cross(b-a,c-a))/2
            areas[axis,end] += area
            offsets[axis,end] += area*displacement[triangle,axis].mean()
    return hull.volume*spans.prod(),areas,offsets
