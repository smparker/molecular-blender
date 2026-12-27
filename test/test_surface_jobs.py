"""Process lifetime and Blender modal cancellation regressions."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from molecular_blender.surface_jobs import SurfaceJob, cancel_all_jobs

try:
    import bpy
except ImportError:
    bpy = None


class TestSurfaceJobLifetime(unittest.TestCase):
    def test_cancel_reaps_process_and_removes_files(self):
        popen = subprocess.Popen
        python = shutil.which('python3') or shutil.which('python')
        with patch('molecular_blender.surface_jobs.subprocess.Popen',
                   side_effect=lambda *args, **kw: popen(
                       [python, '-c', 'import time; time.sleep(60)'], **kw)):
            job = SurfaceJob('unused', {}, {})
        directory = job.directory
        self.assertTrue(job.running)
        start = time.monotonic()
        cancel_all_jobs()
        self.assertLess(time.monotonic() - start, 3)
        self.assertFalse(job.running)
        self.assertIsNotNone(job.process.returncode)
        self.assertFalse(directory.exists())
        with self.assertRaisesRegex(RuntimeError, 'cancelled'):
            job.result()
        job.cancel()  # repeated cleanup is harmless

    def test_worker_ends_with_the_input_that_blender_holds(self):
        root = Path(__file__).resolve().parents[1]
        code = ('import sys, time; from pathlib import Path; sys.path.insert(0, sys.argv[1]); '
                'from molecular_blender.surface_worker import quit_with_parent; '
                'folder = Path(sys.argv[2]); quit_with_parent(folder); print("ready", flush=True)\n'
                # Keep writing, as a worker does that has not finished yet.
                'for i in range(10**9):\n'
                '    try: (folder / f"frame-{i % 50}.pkl").write_bytes(b"")\n'
                '    except OSError: time.sleep(.001)')
        for request in (True, False):
            with self.subTest(request=request), tempfile.TemporaryDirectory() as parent:
                directory = Path(parent, 'job')
                directory.mkdir()
                (directory / ('request.pkl' if request else 'unrelated')).write_bytes(b'')
                with subprocess.Popen([sys.executable, '-c', code, str(root), str(directory)],
                                      stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
                    try:
                        # Without compiled kernels the add-on first prints a warning.
                        self.assertIn(b'ready\n', iter(process.stdout.readline, b''))
                        time.sleep(.3)
                        self.assertIsNone(process.poll())
                        process.stdin.close()
                        self.assertEqual(process.wait(timeout=10), 1)
                    finally:
                        process.kill()
                # Only a job's own directory is removed.
                self.assertEqual([path.name for path in Path(parent).iterdir()], [] if request else ['job'])

    def test_launch_failure_cleans_temporary_directory(self):
        from tempfile import TemporaryDirectory
        temporary = TemporaryDirectory(prefix='surface-launch-test-')
        directory = temporary.name
        with patch('molecular_blender.surface_jobs.tempfile.TemporaryDirectory', return_value=temporary):
            with self.assertRaises(OSError):
                SurfaceJob('/nonexistent/molecular-blender', {}, {})
        self.assertFalse(os.path.exists(directory))


@unittest.skipUnless(bpy, 'requires Blender')
class TestSurfaceWorker(unittest.TestCase):
    def test_phase_alignment_preserves_signed_lobes_and_flags_a_crossing(self):
        import numpy as np
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.molecule import Molecule
        from molecular_blender.orbitals import MOData
        from molecular_blender.plotter import default_options, iter_surface_frames, process_options
        data = molecule_from_file('examples/water-sto-3g.molden', {})
        model = Molecule.from_dict('phase', data)
        flipped = MOData.from_dict(data)
        flipped.coeff = -flipped.coeff
        crossing = MOData.from_dict(data)
        crossing.coeff[[3, 4]] = crossing.coeff[[4, 3]]
        model.orbitals_trajectory = [flipped, flipped, model.orbitals, crossing]
        model.frame_numbers = [0, 1, 3, 4, 7]
        options = default_options(dict(orbital='5', cumulative=False, isovalues='.07', resolution=.25))
        process_options(options)
        def frames(align):
            return [fields for fields, _ in iter_surface_frames(
                model, dict(options, align_orbital_phase=align), indexed=True)]
        aligned = frames(True)
        raw = frames(False)
        for i in (0, 1, 2, 3):
            for expected, actual in zip(aligned[0], aligned[i]):
                np.testing.assert_array_equal(actual['vertices'], expected['vertices'])
                np.testing.assert_array_equal(actual['faces'], expected['faces'])
                self.assertNotIn('ambiguous_phase_frame', actual)
        for original, reversed_sign in zip(raw[0], raw[1]):
            self.assertGreater(np.linalg.norm(original['vertices'].mean(axis=0)
                                              - reversed_sign['vertices'].mean(axis=0)), .1)
        for actual, original in zip(aligned[-1], raw[-1]):
            self.assertEqual(actual['ambiguous_phase_frame'], 8)
            np.testing.assert_array_equal(actual['vertices'], original['vertices'])

    def test_worker_matches_synchronous_result(self):
        import numpy as np
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.molecule import Molecule
        from molecular_blender.plotter import default_options, process_options, compute_surface_vertex_sets
        data = molecule_from_file('examples/fake-atom.molden', {})
        options = default_options(dict(orbital='1', cumulative=False, isovalues='0.05', resolution=0.3))
        process_options(options)
        expected, mapping = compute_surface_vertex_sets(Molecule.from_dict('reference', data), options, indexed=True)
        job = SurfaceJob(bpy.app.binary_path, data, options)
        try:
            job.process.wait(timeout=60)
            actual, actual_mapping = job.result()
            self.assertEqual(actual_mapping, mapping)
            self.assertEqual(len(actual), len(expected))
            for a, b in zip(actual, expected):
                np.testing.assert_array_equal(a['faces'], b['faces'])
                np.testing.assert_array_equal(a['vertices'], b['vertices'])
            self.assertEqual(job.progress()['completed'], job.progress()['total'])
        finally:
            job.close()
        self.assertFalse(job.directory.exists())

    def test_molden_frames_keep_channels_levels_and_legacy_result_order(self):
        import numpy as np
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.molecule import Molecule
        from molecular_blender.plotter import (compute_surface_vertex_sets, default_options,
                                              iter_surface_frames, process_options)
        model = Molecule.from_dict('reference', molecule_from_file('examples/water-sto-3g.molden', {}))
        options = default_options(dict(orbital='lumo,homo', cumulative=True, isovalues='.65',
                                       resolution=.35, keystride=2))
        process_options(options)
        reference, _ = compute_surface_vertex_sets(model, options, indexed=True)
        model.orbitals_trajectory = [model.orbitals]
        model.frame_numbers = [0, 4]
        batches = list(iter_surface_frames(model, options, indexed=True))
        self.assertEqual([list(mapping) for _, mapping in batches], [[1], [9]])
        for i, (fields, mapping) in enumerate(batches):
            self.assertEqual(len(fields), len(reference))
            for field, expected in zip(fields, reference):
                self.assertIn(field['name'], mapping[(1, 9)[i]])
                self.assertEqual(field.get('series', field['name']), expected['name'])
                self.assertEqual(field['isovalue'], expected['isovalue'])
                np.testing.assert_array_equal(field['vertices'], expected['vertices'])
                np.testing.assert_array_equal(field['faces'], expected['faces'])
        collected, _ = compute_surface_vertex_sets(model, options, indexed=True)
        count_lumo = sum(s['name'] == 'lumo' for s in reference) * 2
        count_homo = sum(s['name'] == 'homo' for s in reference) * 2
        self.assertEqual([s.get('series', s['name']) for s in collected],
                         ['lumo'] * count_lumo + ['homo'] * count_homo)

    def test_streamed_trajectory_advances_in_bounded_batches_and_rolls_back(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from molecular_blender.plotter import BlendMoleculeSetup, SurfaceMeshStage
        from molecular_blender.scene_state import owned_objects, persist_surfaces, read_record
        from molecular_blender.surface_operator import SurfaceJobOperator

        original = bpy.context.window.scene
        scene = bpy.data.scenes.new('Streamed surfaces')
        bpy.context.window.scene = scene
        def ids():
            return {item for kind in ('objects', 'meshes', 'curves', 'collections', 'materials', 'actions')
                    for item in getattr(bpy.data, kind)}
        original_ids = ids()
        def cleanup():
            bpy.context.window.scene = original
            bpy.data.batch_remove(ids() - original_ids)
            bpy.data.scenes.remove(scene)
        self.addCleanup(cleanup)
        with TemporaryDirectory() as directory:
            cube = Path(directory) / 'signed.cube'
            samples = [0] * 125
            samples[37], samples[87] = 1, -1
            cube.write_text('signed\nfield\n1 0 0 0\n-5 .2 0 0\n-5 0 .2 0\n-5 0 0 .2\n'
                            '6 0 0 0 0\n' + ' '.join(map(str, samples)))
            term = dict(filename=cube.name, coefficient=1)
            filled = dict(units='au', linear_combination=[term])
            empty = dict(units='au', linear_combination=[term, dict(term, coefficient=-1)])
            path = cube.with_suffix('.json')
            path.write_text(json.dumps(dict(molecules=[dict(item, frame=2*i) for i, item in
                                                        enumerate((filled, empty, filled, filled))])))
            model, styler, options = BlendMoleculeSetup(bpy.context, str(path), cumulative=False,
                                                       isovalues='.5,-.5', remesh=0)
        before = ids()
        obj = model.scene_owner
        record = read_record(obj)
        timer = SimpleNamespace(type='TIMER')
        for outcome in ('escape', 'disable', 'publish_failure', 'finish'):
            with self.subTest(outcome=outcome):
                stage = SurfaceMeshStage(model, styler, options)
                job = SurfaceJob(bpy.app.binary_path, model.surface_input, options,
                                 stream_frames=True, on_close=stage.discard)
                self.addCleanup(job.close)
                op = SurfaceJobOperator()
                op._job, op._stage = job, stage
                op._owner, op._collection = obj, model.scene_collection
                op._cancelled, op._timer = False, None
                op.report = Mock()
                deadline = time.monotonic() + 60
                while not (job.directory / 'frame-1.pkl').exists():
                    self.assertTrue(job.running)
                    self.assertLess(time.monotonic(), deadline)
                    time.sleep(.02)
                self.assertEqual(len(list(job.directory.glob('frame-*.pkl'))), 2)
                self.assertEqual(op.modal(bpy.context, timer), {'RUNNING_MODAL'})
                self.assertEqual(len(stage.definitions), 2)
                self.assertTrue(all(not d['mesh_data'].users for d in stage.definitions))
                self.assertEqual(read_record(obj), record)
                self.assertFalse(owned_objects(obj, 'surface'))
                if outcome == 'disable':
                    cancel_all_jobs()
                if outcome in ('escape', 'disable'):
                    event = SimpleNamespace(type='ESC') if outcome == 'escape' else timer
                    self.assertEqual(op.modal(bpy.context, event), {'CANCELLED'})
                else:
                    from contextlib import nullcontext
                    def fail_after_save(*args):
                        persist_surfaces(*args)
                        raise ValueError('Failed after saving surface definitions')
                    hook = (patch('molecular_blender.scene_state.persist_surfaces', fail_after_save)
                            if outcome == 'publish_failure' else nullcontext())
                    with hook:
                        result = {'RUNNING_MODAL'}
                        while result == {'RUNNING_MODAL'}:
                            self.assertLess(time.monotonic(), deadline)
                            result = op.modal(bpy.context, timer)
                            time.sleep(.01)
                    self.assertEqual(result, {'CANCELLED'} if outcome == 'publish_failure' else {'FINISHED'})
                self.assertFalse(job.directory.exists())
                if outcome != 'finish':
                    self.assertEqual(ids(), before)
                    self.assertEqual(read_record(obj), record)

        objects = owned_objects(obj, 'surface')
        self.assertEqual(len(objects), 6)
        self.assertEqual(len({s['group'] for s in read_record(obj)['surfaces']}), 1)
        for timepoint, count in ((1, 2), (3, 0), (4, 0), (5, 2), (7, 2)):
            scene.frame_set(timepoint)
            self.assertEqual(sum(not o.hide_viewport and not o.hide_render for o in objects), count)

    @unittest.skipUnless(os.name == 'posix', 'finds the worker by its process ID')
    def test_worker_ends_when_blender_crashes(self):
        # The worker of a five-frame trajectory waits while two frames are unread.
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as folder:
            samples = [0] * 125
            samples[37], samples[87] = 1, -1
            Path(folder, 'signed.cube').write_text('signed\nfield\n1 0 0 0\n-5 .2 0 0\n-5 0 .2 0\n-5 0 0 .2\n'
                                                   '6 0 0 0 0\n' + ' '.join(map(str, samples)))
            entry = dict(units='au', linear_combination=[dict(filename='signed.cube', coefficient=1)])
            manifest = Path(folder, 'path.json')
            manifest.write_text(json.dumps(dict(molecules=[dict(entry, frame=i) for i in range(5)])))
            script = Path(folder, 'crash.py')
            script.write_text(f"""
import os, sys, time
sys.path.insert(0, {str(root)!r})
import bpy
from molecular_blender.plotter import BlendMoleculeSetup
from molecular_blender.surface_jobs import SurfaceJob
model, _, options = BlendMoleculeSetup(bpy.context, {str(manifest)!r}, cumulative=False, isovalues='.5,-.5', remesh=0)
job = SurfaceJob(bpy.app.binary_path, model.surface_input, options, stream_frames=True)
while job.running and not (job.directory / 'frame-1.pkl').exists():
    time.sleep(.02)
time.sleep(.2)
if job.running:
    print('WORKER', job.process.pid, job.directory, flush=True)
os._exit(3)
""")
            blender = subprocess.run([bpy.app.binary_path, '--background', '--factory-startup', '--python', str(script)],
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
        output = blender.stdout.decode(errors='replace')
        self.assertEqual(blender.returncode, 3, output)
        _, pid, directory = next(line for line in output.splitlines() if line.startswith('WORKER ')).split(' ', 2)
        def alive():
            state = subprocess.run(['ps', '-o', 'stat=', '-p', pid], stdout=subprocess.PIPE).stdout.strip()
            return bool(state) and not state.startswith(b'Z')
        deadline = time.monotonic() + 10
        while alive() and time.monotonic() < deadline:
            time.sleep(.05)
        if alive():
            os.kill(int(pid), 9)
            self.fail('The worker outlived Blender')
        self.assertFalse(os.path.exists(directory))

    def test_worker_reports_errors(self):
        job = SurfaceJob(bpy.app.binary_path, {}, {})
        try:
            job.process.wait(timeout=60)
            with self.assertRaisesRegex(RuntimeError, 'atoms'):
                job.result()
        finally:
            job.close()

    def test_escape_and_deleted_owner_discard_results(self):
        from molecular_blender import MolecularBlender
        for event, owner_exists in [('ESC', True), ('TIMER', False)]:
            job = Mock()
            wm = Mock()
            context = SimpleNamespace(window_manager=wm, workspace=Mock())
            op = SimpleNamespace(_cancelled=False, _job=job, _timer='timer',
                                 _owner_exists=lambda: owner_exists)
            op._cleanup = lambda ctx: MolecularBlender._cleanup(op, ctx)
            op.cancel = lambda ctx: MolecularBlender.cancel(op, ctx)
            with patch('molecular_blender.surface_operator.create_surface_meshes') as create:
                self.assertEqual(MolecularBlender.modal(op, context, SimpleNamespace(type=event)), {'CANCELLED'})
                create.assert_not_called()
            job.cancel.assert_called_once()
            self.assertIsNone(op._job)
            self.assertIsNone(op._timer)
            wm.event_timer_remove.assert_called_once_with('timer')
