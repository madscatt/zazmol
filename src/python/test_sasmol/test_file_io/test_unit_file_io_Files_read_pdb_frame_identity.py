'''Frames 2+ of a multi-model PDB must describe the same atoms, row by row.'''
import os
import shutil
import tempfile
import unittest

import sasmol.system as system


def row(serial, name, x, resname='ALA', chain='A', resid=1, loc=' ',
        icode=' ', segname='PROT'):
    return ('ATOM  %5d  %-3s%1s%-4s%1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f'
            '      %-4s%2s\n' % (serial, name, loc, resname, chain, resid, icode,
                                 x, 0.0, 0.0, 1.0, 0.0, segname, name[0]))


def models(*frames):
    text = ''
    for number, rows in enumerate(frames, 1):
        text += 'MODEL %8d\n' % number + ''.join(rows) + 'ENDMDL\n'
    return text + 'END\n'


FIRST = [row(1, 'N', 11.0), row(2, 'CA', 12.0)]


class Test_read_pdb_frame_identity(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def read(self, text, **kwargs):
        path = os.path.join(self.tmp, 'frames.pdb')
        with open(path, 'w') as outfile:
            outfile.write(text)
        molecule = system.Molecule()
        molecule.read_pdb(path, **kwargs)
        return molecule

    def test_ordered_models_are_read(self):
        molecule = self.read(models(FIRST, [row(1, 'N', 21.0),
                                            row(2, 'CA', 22.0)]))
        self.assertEqual(list(molecule.coor()[1, :, 0]), [21.0, 22.0])

    def test_end_separated_frames_are_read(self):
        text = (''.join(FIRST) + 'END\n' + row(1, 'N', 21.0)
                + row(2, 'CA', 22.0) + 'END\n')
        molecule = self.read(text)
        self.assertEqual(list(molecule.coor()[1, :, 0]), [21.0, 22.0])

    def test_renumbered_serials_are_accepted(self):
        molecule = self.read(models(FIRST, [row(101, 'N', 21.0),
                                            row(102, 'CA', 22.0)]))
        self.assertEqual(list(molecule.coor()[1, :, 0]), [21.0, 22.0])

    def test_blank_later_segment_name_is_accepted(self):
        molecule = self.read(models(FIRST, [row(1, 'N', 21.0, segname=''),
                                            row(2, 'CA', 22.0, segname='')]))
        self.assertEqual(list(molecule.coor()[1, :, 0]), [21.0, 22.0])

    def test_swapped_rows_are_rejected(self):
        text = models(FIRST, [row(2, 'CA', 22.0), row(1, 'N', 21.0)])
        for kwargs in ({}, {'pdbscan': True}):
            with self.assertRaisesRegex(ValueError, 'model 2, atom row 1'):
                self.read(text, **kwargs)

    def test_each_identity_field_is_checked(self):
        changes = [{'name': 'CB'}, {'loc': 'B'}, {'resname': 'GLY'},
                   {'chain': 'B'}, {'resid': 2}, {'icode': 'A'},
                   {'segname': 'DNA1'}]
        for change in changes:
            second = dict({'serial': 2, 'name': 'CA', 'x': 22.0}, **change)
            text = models(FIRST, [row(1, 'N', 21.0), row(**second)])
            with self.subTest(change=change):
                with self.assertRaisesRegex(ValueError, 'model 2, atom row 2'):
                    self.read(text)


if __name__ == '__main__':
    unittest.main()
