"""Installer checks use temporary addon trees and never touch Blender settings."""

from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import blender_setup


class TestAddonFiles(unittest.TestCase):
    def test_neighboring_ignored_folders_are_all_skipped(self):
        from _setuputils.addon_files import iterRelativeAddonFiles, iterRelativeExportCFiles
        with tempfile.TemporaryDirectory() as root:
            for name in ('__init__.py', 'data/table.py', '.git/config', '__pycache__/a.pyc',
                         'data/.git/config', 'data/__pycache__/b.pyc'):
                path = Path(root, name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text('')
            for files in (iterRelativeAddonFiles, iterRelativeExportCFiles):
                with self.subTest(files=files.__name__):
                    self.assertEqual({Path(name).as_posix() for name in files(root)}, {'__init__.py', 'data/table.py'})


class TestInstallTargets(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.source = self.root / 'source'
        (self.source / 'molecular_blender').mkdir(parents=True)
        (self.source / 'molecular_blender' / 'version').write_text('new')
        self.versions = [self.root / version for version in ('4.3', '4.10')]
        for path in self.versions:
            addon = path / 'scripts/addons/molecular_blender'
            addon.mkdir(parents=True)
            (addon / 'version').write_text('old')
        self.addCleanup(patch.stopall)
        patch.object(blender_setup, 'currentDirectory', str(self.source)).start()
        patch.object(blender_setup, 'find_user_blender_dirs',
                     return_value=[str(path) for path in self.versions]).start()
        self.output = io.StringIO()

    def test_selected_version_only(self):
        with redirect_stdout(self.output):
            blender_setup.install(link_target='4.10')
        self.assertEqual((self.versions[0] / 'scripts/addons/molecular_blender/version').read_text(), 'old')
        self.assertEqual((self.versions[1] / 'scripts/addons/molecular_blender/version').read_text(), 'new')
        self.assertIn('replaces existing installation', self.output.getvalue())

    def test_dry_run_and_invalid_targets_preserve_installations(self):
        with redirect_stdout(self.output):
            targets = blender_setup.install(link_target='4.3,4.10', dry_run=True)
        self.assertEqual(len(targets), 2)
        with self.assertRaisesRegex(ValueError, 'Unknown Blender install target'):
            blender_setup.install(link_target='4.3,99.0')
        for path in self.versions:
            self.assertEqual((path / 'scripts/addons/molecular_blender/version').read_text(), 'old')

    @unittest.skipIf(os.name == 'nt', 'symlink creation requires Windows privileges')
    def test_replace_dangling_link(self):
        target = self.versions[0] / 'scripts/addons/molecular_blender'
        import shutil
        shutil.rmtree(target)
        target.symlink_to(self.root / 'missing', target_is_directory=True)
        with redirect_stdout(self.output):
            blender_setup.install(install_mode='link', link_target='4.3')
        self.assertTrue(target.is_symlink())
        self.assertEqual((target / 'version').read_text(), 'new')


class TestBuildTarget(unittest.TestCase):
    def test_abi_and_architecture_must_match_before_compiling(self):
        import json
        import platform
        import sysconfig

        suffix = sysconfig.get_config_var('EXT_SUFFIX')
        machine = platform.machine().lower()
        for abi, arch in ((suffix, machine), ('different-ABI', machine), (suffix, 'other-CPU')):
            with self.subTest(abi=abi, arch=arch):
                output = 'MB_BUILD_RUNTIME ' + json.dumps(['Blender test', '1.24.3', abi, arch])
                with patch('blender_setup.subprocess.check_output', return_value=output), \
                        patch('blender_setup.subprocess.run') as compile_extensions, redirect_stdout(io.StringIO()):
                    if (abi, arch) == (suffix, machine):
                        blender_setup.build('selected-blender')
                        compile_extensions.assert_called_once()
                    else:
                        with self.assertRaisesRegex(ValueError, 'same ABI and architecture'):
                            blender_setup.build('selected-blender')
                        compile_extensions.assert_not_called()


class TestBlenderDiscovery(unittest.TestCase):
    def test_linux_missing_roots_and_numeric_version_order(self):
        from _setuputils import generic
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            home = root / 'home'
            xdg = root / 'xdg'
            for version in ('4.9', '4.10', 'not-a-version'):
                (xdg / 'blender' / version).mkdir(parents=True)
            (xdg / 'blender/4.8').write_text('a file, not a configuration directory')
            with patch.multiple(generic, onLinux=True, onMacOS=False, onWindows=False), \
                    patch.dict(os.environ, HOME=str(home), XDG_CONFIG_HOME=str(xdg)):
                paths = generic.find_user_blender_dirs()
                self.assertEqual([Path(path).name for path in paths], ['4.9', '4.10'])
            with patch.multiple(generic, onLinux=True, onMacOS=False, onWindows=False), \
                    patch.dict(os.environ, HOME=str(home)):
                os.environ.pop('XDG_CONFIG_HOME', None)
                self.assertEqual(generic.find_user_blender_dirs(), [])
