"""Failed geometry imports must leave a styled scene ready for another attempt."""
import os
import tempfile
import unittest
from unittest.mock import patch

try:
    import bpy
except ImportError:
    bpy = None


@unittest.skipUnless(bpy, 'requires Blender')
class TestGeometryRollback(unittest.TestCase):
    def setUp(self):
        self.scene = bpy.data.scenes.new('Rollback figure')
        self.original_scene = bpy.context.window.scene
        bpy.context.window.scene = self.scene
        self.before = self.ids()
        mesh = bpy.data.meshes.new('Figure geometry')
        mesh.from_pydata([(1., 2., 3.)], [], [])
        self.figure = bpy.data.objects.new('Figure', mesh)
        self.scene.collection.objects.link(self.figure)
        self.figure.select_set(True)
        bpy.context.view_layer.objects.active = self.figure
        self.figure.location = (4., 5., 6.)

    @staticmethod
    def ids():
        return {item for kind in ('objects', 'collections', 'meshes', 'curves', 'metaballs', 'materials', 'actions')
                for item in getattr(bpy.data, kind)}

    def tearDown(self):
        if bpy.context.mode != 'OBJECT':
            bpy.ops.object.mode_set(mode='OBJECT')
        bpy.context.window.scene = self.original_scene
        bpy.data.batch_remove(self.ids() - self.before)
        bpy.data.scenes.remove(self.scene)

    def test_failed_bonds_restore_edit_mode_and_allow_retry(self):
        from molecular_blender import plotter
        bpy.ops.object.mode_set(mode='EDIT')
        before = self.ids()
        bind = plotter.bind_bond_endpoints
        curves = []
        other = []
        def fail(bond, first, second):
            curves.append(bond.name)
            bind(bond, first, second)
            if len(curves) == 3:
                # An unrelated datablock created during the same call must survive.
                other.append(bpy.data.materials.new('Separate figure material'))
                raise ValueError('injected bond failure')

        args = dict(draw_bond_orders=True, plot_style='sticks', hook_atoms='on',
                    ignore_hydrogen=False, isovalues='')
        with patch('molecular_blender.scene_geometry.bind_bond_endpoints', fail), self.assertRaisesRegex(ValueError, 'bond failure'):
            plotter.BlendMoleculeSetup(bpy.context, 'examples/bond_orders.sdf', **args)
        self.assertEqual(len(curves), 3)
        self.assertEqual(self.ids(), before | set(other))
        self.assertEqual(bpy.context.mode, 'EDIT_MESH')
        self.assertEqual(self.figure, bpy.context.view_layer.objects.active)
        self.assertEqual(set(bpy.context.selected_objects), {self.figure})
        self.assertEqual(tuple(self.figure.location), (4., 5., 6.))
        self.assertEqual(len(self.figure.data.vertices), 1)
        model, _, _ = plotter.BlendMoleculeSetup(bpy.context, 'examples/bond_orders.sdf', **args)
        self.assertTrue(model.scene_owner.get('mb_molecule'))
        self.assertEqual(len(model.bonds), 8)

    def test_failure_after_keyframing_or_wire_conversion_restores_selection(self):
        from molecular_blender.plotter import BlendMoleculeSetup
        second = bpy.data.objects.new('Other selected object', None)
        self.scene.collection.objects.link(second)
        second.select_set(True)
        for file, settings in [('examples/benzopentyl_twist.xyz', dict(charges='scale')),
                               ('examples/water-sto-3g.molden', dict(object_type='wireframe'))]:
            with self.subTest(file=file):
                before = self.ids()
                with patch('molecular_blender.scene_state.persist_molecule', side_effect=ValueError('late failure')):
                    with self.assertRaisesRegex(ValueError, 'late failure'):
                        BlendMoleculeSetup(bpy.context, file, isovalues='', **settings)
                self.assertEqual(before, self.ids())
                self.assertEqual(set(bpy.context.selected_objects), {self.figure, second})
                self.assertEqual(bpy.context.view_layer.objects.active, self.figure)

    def test_second_molecule_uses_its_own_charges_and_recycled_ring(self):
        from molecular_blender.plotter import BlendMoleculeSetup
        args = dict(find_aromatic=True, charges='scale', recycle_materials=True, isovalues='')
        foreign = bpy.data.materials.new('ring_mat')
        models = [BlendMoleculeSetup(bpy.context, 'examples/tetracene_dimer.xyz', **args)[0] for _ in range(2)]
        ring = bpy.data.materials[models[0].materials["ring"]]
        self.assertNotEqual(ring, foreign)
        for model in models:
            rings = [obj for obj in model.scene_owner.children_recursive if obj.name.startswith(model.name + '_ring')]
            self.assertTrue(rings)
            self.assertTrue(all(obj.active_material == ring for obj in rings))
            bpy.context.view_layer.update()
            for obj in rings:
                for vertex in obj.data.vertices:
                    self.assertLess((obj.matrix_world @ vertex.co - vertex.co).length, 1e-5)
            for atom in model.atoms:
                if atom.hidden:
                    continue
                for name in (atom.name, atom.plus_charge, atom.neg_charge):
                    self.assertLess((bpy.data.objects[name].matrix_world.translation - atom.position).length, 1e-5)
            atom = model.atoms[0]
            self.assertEqual(bpy.data.objects[atom.plus_charge].active_material.name, model.pluscharge_mat)
            self.assertEqual(bpy.data.objects[atom.neg_charge].active_material.name, model.negcharge_mat)
        # Match the default field ramp: blue for positive, red for negative.
        for model in models:
            for name, strongest in ((model.pluscharge_mat, 2), (model.negcharge_mat, 0)):
                material = bpy.data.materials[name]
                shader = next(n for n in material.node_tree.nodes if n.type == 'BSDF_DIFFUSE')
                for color in (material.diffuse_color, shader.inputs['Color'].default_value):
                    self.assertEqual(max(range(3), key=lambda i: color[i]), strongest)
        self.assertNotEqual(models[0].pluscharge_mat, models[1].pluscharge_mat)
        self.assertNotEqual(models[0].negcharge_mat, models[1].negcharge_mat)

    def test_cube_with_a_dummy_atom(self):
        from molecular_blender.plotter import BlendMoleculeSetup
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 'ghost.cube')
            with open(path, 'w') as stream:
                stream.write('ghost\n\n2 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n'
                             '0 0. 0 0 0\n8 8. 0 0 9\n1 2 3 4 5 6 7 8\n')
            model, _, _ = BlendMoleculeSetup(bpy.context, path, isovalues='')
        self.assertEqual([atom.element.symbol for atom in model.atoms], ['q', 'o'])
        colors = {tuple(bpy.data.objects[atom.name].active_material.diffuse_color) for atom in model.atoms}
        self.assertEqual(len(colors), 2)

    def test_both_palettes_color_every_atomic_number(self):
        from molecular_blender.periodictable import elements, symbols
        from molecular_blender.stylers import get_styler
        for colors in ('default', 'vmd'):
            styler = get_styler(dict(colors=colors))
            for symbol in symbols:  # including the dummy atom at 0
                with self.subTest(colors=colors, symbol=symbol):
                    self.assertEqual(len(styler.element_color(elements[symbol])), 4)

    def test_names_fill_holes_and_charge_spheres_animate_independently(self):
        from pathlib import Path
        import tempfile
        from molecular_blender.plotter import BlendMoleculeSetup

        # Simulate names that survived another import after its molecule root was removed.
        for name in ('probe_c0', 'probe_c2'):
            self.scene.collection.objects.link(bpy.data.objects.new(name, None))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'probe.xyz'
            path.write_text('3\nfirst\nC 0 0 0 1.0\nC 3 0 0 -0.5\nO 6 0 0 0\n'
                            '3\nsecond\nC 1 0 0 -0.5\nC 4 0 0 1.0\nO 7 0 0 0\n')
            model, _, _ = BlendMoleculeSetup(bpy.context, str(path), charges='scale',
                charge_offset=1.0, isovalues='', bond_thickness=0, trajectory_interpolation='hold')
        a, b, oxygen = model.atoms
        self.assertEqual([a.name, b.name, oxygen.name], ['probe_c1', 'probe_c3', 'probe_o0'])
        self.assertIsNone(bpy.data.objects['probe_c0'].parent)
        overlays = model.scene_collection.children['probe-charges']
        self.assertEqual(len(overlays.objects), 6)
        self.assertEqual(set(o.users_collection[0] for o in overlays.objects), {overlays})
        self.assertEqual(len({o.data for o in overlays.objects}), 4)
        for attr in ('plus_charge', 'neg_charge'):
            self.assertEqual(overlays.objects[getattr(a, attr)].data, overlays.objects[getattr(b, attr)].data)
        self.assertNotEqual(overlays.objects[a.plus_charge].data, bpy.data.objects[a.name].data)
        for frame, values in [(1, (1, 0, 0, -.5)), (2, (0, -.5, 1, 0))]:
            self.scene.frame_set(frame)
            for name, value in zip((a.plus_charge, a.neg_charge, b.plus_charge, b.neg_charge), values):
                obj = overlays.objects[name]
                self.assertAlmostEqual(obj.scale.x, model.scale(abs(value)).x)
                self.assertLess((obj.matrix_world.translation - obj.parent.matrix_world.translation).length, 1e-5)
