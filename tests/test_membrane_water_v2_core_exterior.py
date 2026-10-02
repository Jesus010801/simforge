"""Binary 3D exterior reachability, independent of pathway identity (promoted from WIP)."""
import numpy as np
import pytest

from tests.membrane_water_fixtures import fixture, molecular_tube, write_molecular_fixture
from validators.membrane_water_v2.core_exterior import (
    exterior_from_field, classify_core_points, build_core_exterior, map_core_waters,
)


@pytest.mark.parametrize('kind',['none','solid','gap'])
def test_no_internal_space_in_lateral_membrane(kind):
    f,m,_=fixture(kind)
    result=exterior_from_field(f,m)
    assert not result.internal.any()
    np.testing.assert_array_equal(result.exterior,result.core_free)


@pytest.mark.parametrize('kind',['tube','two','cavity'])
def test_protein_separated_internal_space(kind):
    f,m,center=fixture(kind)
    result=exterior_from_field(f,m)
    points=np.array([[1.5,3,3],[4.5,3,3]]) if kind=='two' else center[None,:]
    cls,_=classify_core_points(result,points)
    assert set(cls)=={'protein_internal_core'}
    assert result.component_count==(2 if kind=='two' else 1)
    cls,_=classify_core_points(result,np.array([[5.7,3,3],[5.7,3,5.7]]))
    assert cls.tolist()==['external_core','outside_core']
    assert not (result.internal & result.exterior).any()
    np.testing.assert_array_equal(result.internal | result.exterior,result.core_free)


def test_single_slice_lateral_opening_exposes_entire_lumen():
    f,m,center=fixture('tube')
    xyz=f.lattice.points(np.arange(np.prod(f.lattice.shape))).reshape(*f.lattice.shape,3)
    opening=(xyz[...,0]>3)&(abs(xyz[...,1]-3)<.3)&(abs(xyz[...,2]-3)<.1)
    f.nominal_free |= opening
    result=exterior_from_field(f,m)
    assert not result.internal.any()
    cls,_=classify_core_points(result,np.array([[3,3,2.],[3,3,4.]]))
    assert cls.tolist()==['external_core']*2


def test_tube_opening_inside_core_differs_from_bulk_reservoir_access():
    f,m,_=fixture('tube')
    xyz=f.lattice.points(np.arange(np.prod(f.lattice.shape))).reshape(*f.lattice.shape,3)
    # Stop the tube before the upper core boundary. Flood ascends then descends.
    f.nominal_free[xyz[...,2]>3.8]=True
    result=exterior_from_field(f,m)
    assert not result.internal.any()
    # Opening beyond the core must not admit flood via the bulk reservoir.
    f,m,_=fixture('tube');f.nominal_free[xyz[...,2]>4.8]=True
    assert exterior_from_field(f,m).internal.any()


@pytest.mark.parametrize('axis',[0,1,2])
def test_pbc_seam_lumen_is_not_a_box_boundary_exterior_seed(axis):
    f,m,center=fixture('tube',axis=axis,seam=True)
    result=exterior_from_field(f,m)
    points=np.array([center,center+f.lattice.cell.matrix[:,m.tangent_axes[0]]])
    cls,ids=classify_core_points(result,points)
    assert cls.tolist()==['protein_internal_core']*2
    assert ids.tolist()==[1,1]
    assert result.component_count==1


def test_component_ids_are_reporting_only():
    f,m,center=fixture('tube');result=exterior_from_field(f,m)
    before,_=classify_core_points(result,center[None,:])
    result.labels[:]=0
    after,ids=classify_core_points(result,center[None,:])
    assert before.tolist()==after.tolist()==['protein_internal_core']
    assert ids.tolist()==[0]


def test_unsupported_patch_does_not_preserve_lateral_core():
    f,m,_=fixture('none');m.supported[:10,:10]=False
    result=exterior_from_field(f,m)
    cls,_=classify_core_points(result,np.array([[.2,.2,3]]))
    assert cls.tolist()==['external_core']
    m.supported[:]=False
    with pytest.raises(ValueError,match='supported membrane'):
        exterior_from_field(f,m)


def test_mixed_lipid_protein_open_pocket_is_external():
    from validators.membrane_water_v2.models import SystemGeometry
    g=molecular_tube()
    # A lipid wall closes the apparent pocket, but cannot block protein-only flood.
    g.species[(g.coordinates[:,0]>3)&(abs(g.coordinates[:,1]-3)<.6)]=2
    _,m,_=fixture('tube')
    result=build_core_exterior(g,membrane=m)
    cls,_=classify_core_points(result,np.array([[3,3,3]]))
    assert cls.tolist()==['external_core']
    assert result.component_count==0


def test_normal_periodic_slab_is_unwrapped_without_bulk_shortcut():
    f,m,_=fixture('tube');m.center_fraction=0.
    result=exterior_from_field(f,m)
    cls,ids=classify_core_points(result,np.array([[3,3,.1],[3,3,5.9]]))
    assert cls.tolist()==['protein_internal_core']*2
    assert ids.tolist()==[1,1]


def test_end_to_end_molecule_mapping(tmp_path):
    from validators.membrane_water_v2.identity import load_system
    system=load_system(write_molecular_fixture(tmp_path/'input.gro'))
    result=build_core_exterior(system.geometry)
    mappings=map_core_waters(system,result)
    assert [m['classification'] for m in mappings]==[
        'protein_internal_core','external_core','outside_core','hard_clash','protein_internal_core']
    assert sum(m['membrane_core'] for m in mappings)==4


@pytest.mark.parametrize('kind',['none','solid','tube','varying','two','cavity','gap','seam'])
def test_molecular_excluded_volume_to_binary_geometry(kind):
    from validators.membrane_water_v2.models import SystemGeometry
    f,m,center=fixture('tube' if kind=='seam' else kind,seam=kind=='seam')
    coords=f.lattice.points(np.flatnonzero(~f.nominal_free))
    if kind=='gap':coords=coords[~((coords[:,0]>3)&(abs(coords[:,1]-3)<.6))]
    n=len(coords)
    geometry=SystemGeometry(f.lattice.cell,coords,np.full(n,.17),np.ones(n,np.uint8),
                            ('C',)*n,np.arange(n),np.ones(n,bool))
    result=build_core_exterior(geometry,membrane=m)
    if kind in {'none','solid','gap'}:
        assert not result.internal.any()
    else:
        assert result.component_count==(2 if kind=='two' else 1)
        points=np.array([[1.5,3,3],[4.5,3,3]]) if kind=='two' else center[None,:]
        cls,_=classify_core_points(result,points)
        assert set(cls)=={'protein_internal_core'}


def test_periodic_26_connectivity_matches_independent_voxel_flood():
    from itertools import product
    from validators.membrane_water_v2.core_exterior import _periodic_components
    rng=np.random.default_rng(731)
    periodic=(True,False,True);shape=(5,6,7)
    steps=[s for s in product((-1,0,1),repeat=3) if s!=(0,0,0)]
    for _ in range(15):
        mask=rng.random(shape)<.12
        labels,count=_periodic_components(mask,periodic)
        groups=[];seen=set()
        for seed_array in np.argwhere(mask):
            seed=tuple(seed_array)
            if seed in seen:continue
            seen.add(seed);group={seed};stack=[seed]
            while stack:
                a=stack.pop()
                for delta in steps:
                    b=tuple(x+d for x,d in zip(a,delta))
                    if not 0<=b[1]<shape[1]:continue
                    b=(b[0]%shape[0],b[1],b[2]%shape[2])
                    if mask[b] and b not in seen:
                        seen.add(b);group.add(b);stack.append(b)
            groups.append(group)
        assert count==len(groups)
        for group in groups:
            ids={int(labels[p]) for p in group}
            assert len(ids)==1
            assert int(np.sum(labels==next(iter(ids))))==len(group)


def test_cleaned_export_is_remapped_and_preserves_whole_molecules(tmp_path):
    """Production replacement of the former scripts/ export test: the transactional
    cleanup removes whole molecules and its output has no removable water left."""
    from core.membrane_ops.classify import classify_membrane_water
    from core.membrane_ops.clean import clean_membrane_water
    from tests.membrane_water_fixtures import write_channel_system
    write_channel_system(tmp_path)
    original = (tmp_path / 'system.gro').read_bytes()
    r = clean_membrane_water(tmp_path / 'system.gro', tmp_path / 'topol.top', tmp_path / 'clean.gro',
                             tmp_path / 'clean.top')
    assert r.ok and r.changed and r.n_removed == 3 and r.n_output_water == 4
    again = classify_membrane_water(tmp_path / 'clean.gro', tmp_path / 'clean.top')
    assert again.action_counts['remove'] == 0
    assert (tmp_path / 'system.gro').read_bytes() == original


def test_uncertainty_does_not_override_exterior_reachability():
    f,m,_=fixture('gap')
    f.uncertain[:]=True
    result=exterior_from_field(f,m)
    cls,_=classify_core_points(result,np.array([[3,3,3]]))
    assert cls.tolist()==['external_core']
