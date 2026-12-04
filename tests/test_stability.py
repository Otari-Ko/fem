"""Exercise monitored solves, reference mass fitting and stopped output on real meshes."""
import copy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


def main(binary, root):
    fixture = root / 'examples/crystal_plasticity_single'
    base = json.loads((fixture / 'shear.json').read_text())
    base['mesh'].update(path=str(fixture / 'cube.msh'), density=1, default_integration={'rule': 'reduced'})
    base['materials'] = {'body': {'type': 'neo_hookean', 'params': {'mu': 3, 'k': 5}}}
    base['boundary_conditions']['amplitudes']['shear'] = {'type': 'one_minus_cos', 'T': .04}
    base['time'] = {'dt': .01, 't_end': .04}
    base['output'].update(directory='.', every_n_steps=1)
    base['stability'] = {'enabled': True, 'quasistatic': False}
    with tempfile.TemporaryDirectory() as tmp:
        def run(name, case, args=(), failure=None):
            d = Path(tmp)/name
            d.mkdir()
            (d/'case.json').write_text(json.dumps(case))
            result = subprocess.run([binary, 'case.json', *args], cwd=d, capture_output=True, text=True)
            if failure:
                assert result.returncode and failure in result.stderr, (name,result.stderr)
            else:
                assert result.returncode == 0, (name,result.stderr)
            return d, result.stdout + result.stderr

        run('affine',base)
        c = copy.deepcopy(base)
        c['time']['dt'] = .2
        run('cfl',c,['--check-stability'],'COURANT')
        c = copy.deepcopy(base)
        c['stability']['quasistatic'] = True
        run('passes-stop',c,['--check-stability'],'QUASISTATIC')
        c['stability']['rise_time'] = 1e4
        run('known-cosine-rise',c,['--check-stability'],'QUASISTATIC')
        del c['stability']['rise_time']
        # c=3, rise time=.02. Test the agreed boundaries including equality.
        for n in (10,20,30):
            c['stability']['travel_length'] = .06/n
            d, log = run(f'passes-{n}',c,['--check-stability'])
            assert ('STABILITY WARNING' in log) == (n < 30)
            assert not list(d.glob('*.vtu'))
        c = copy.deepcopy(base)
        c['boundary_conditions']['amplitudes']['shear'] = {'type':'ramp','t0':0,'t1':1,'v0':0,'v1':1}
        run('abrupt',c,['--check-stability'],'SMOOTH_START')
        c['stability']['smooth_start'] = False
        run('ramp-allowed',c,['--check-stability'])
        c = copy.deepcopy(base)
        # On a warped top face the same prescribed translation on all four
        # top nodes and zero translation on the bottom is non-affine.
        skew = Path(tmp)/'warped.msh'
        skew.write_text((fixture/'cube.msh').read_text().replace('\n1 1 1\n','\n1 0.6 1\n'))
        c['mesh']['path'] = str(skew)
        c['stability']['hourglass_limit'] = .001
        d, log = run('non-affine',c,failure='HOURGLASS')
        assert 'step=1 ' in log
        datasets = ET.parse(d/'single.pvd').findall('.//DataSet')
        assert len(datasets) == 1 and datasets[0].get('timestep') == '0'
        assert len(list(d.glob('*.vtu'))) == 1
        c['mesh']['default_integration']['rule'] = 'full'
        run('full-no-hourglass',c)
        c = copy.deepcopy(base)
        c['boundary_conditions']['boundary'][1]['fix'] = ['z']
        c['boundary_conditions']['boundary'][-1].update(fix=['y'],value=-2.)
        run('inversion',c,failure='GEOMETRY')
        c = copy.deepcopy(base)
        c['materials'] = json.loads((fixture/'shear.json').read_text())['materials']
        c['materials']['body']['params']['eta'] = .00001
        c['stability']['courant'] = False
        run('slip',c,failure='RELAXATION')
        c = copy.deepcopy(base)
        c['mesh'].update(path=str(root/'tests/fixtures/two_blocks_2d.msh'),problem_type='plane_strain',mass_from_dt=True)
        c['boundary_conditions'] = {'boundary':[]}
        c['time']['dt'] = .1
        # Unit Quad4 has h=1/(2 sqrt(2)), M=9. Each unit cell
        # contributes .18 to each of four corners; node tag 2 is shared.
        for tag, mass in [(1,.18),(2,.36)]:
            _, log = run(f'mass-{tag}',c,['--inspect-mass',str(tag)])
            result = json.loads(log.split('nodal_mass ')[-1])
            for key, expected in [('node_mass',mass),('total',1.44),('minimum',.18),('maximum',.36)]:
                assert math.isclose(result[key],expected,rel_tol=1e-12),(key,result)
        del c['mesh']['density']
        run('fitted-equality',c,['--check-stability'])
        # Revolve two triangles in the r-z plane. Their distinct centroid
        # radii give distinct volumes, and node 1 receives both mass shares.
        tri = Path(tmp)/'ring.msh'
        tri.write_text("""$MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 4 1 4
2 1 0 4
1
2
3
4
1 0 0
2 0 0
2 1 0
1 1 0
$EndNodes
$Elements
1 2 1 2
2 1 2 2
1 1 2 3
2 1 3 4
$EndElements
""")
        ring = copy.deepcopy(c)
        ring['mesh'].update(path=str(tri), problem_type='axisymmetric')
        h = 1 / (2 + math.sqrt(2))
        density = 9 * (ring['time']['dt'] / h)**2
        total = 3 * math.pi * density  # pi * (2**2 - 1**2) * 1
        _, log = run('tri3-axisymmetric-mass',ring,['--inspect-mass','1'])
        values = json.loads(log.split('nodal_mass ')[-1])
        for key, expected in [('total',total),('node_mass',total/3),('minimum',4*total/27)]:
            assert math.isclose(values[key],expected,rel_tol=1e-12),(key,values)
        run('tri3-axisymmetric-fitted',ring)
        c['mesh']['node_mass'] = 1
        run('ambiguous-mass',c,['--inspect-mass'],'cannot be combined')


if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
