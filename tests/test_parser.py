from os import path
import pyteomics
pyteomics.__path__ = [path.abspath(path.join(path.dirname(__file__), path.pardir, 'pyteomics'))]
import unittest
import numpy as np
from pyteomics import parser, proforma
from pyteomics.auxiliary import PyteomicsError
from string import ascii_uppercase as uppercase
import random


class ParserTest(unittest.TestCase):
    def setUp(self):
        self.simple_sequences = [''.join(random.choice(uppercase) for i in range(
            int(random.uniform(1, 20)))) for j in range(10)]
        self.labels = ['A', 'B', 'C', 'N', 'X']
        self.extlabels = self.labels[:]
        self.potential = {'pot': ['X', 'A', 'B'], 'otherpot': ['A', 'C'],
                'N-': ['N'], '-C': ['C']}
        self.constant = {'const': ['B']}
        self.extlabels.extend(('pot', 'otherpot', 'const', '-C', 'N-'))

    def test_parse_simple(self):
        for seq in self.simple_sequences:
            self.assertEqual(seq, ''.join(parser.parse(seq, labels=uppercase)))

    def test_parse(self):
        self.assertEqual(
            [('P',), ('E',), ('P',), ('T',), ('I',), ('D',), ('E',)],
            parser.parse('PEPTIDE', split=True))
        self.assertEqual(['P', 'E', 'P', 'T', 'I', 'D', 'E'],
            parser.parse('H-PEPTIDE'))
        for seq in ['PEPTIDE', 'H-PEPTIDE', 'PEPTIDE-OH', 'H-PEPTIDE-OH']:
            self.assertEqual(['H-', 'P', 'E', 'P', 'T', 'I', 'D', 'E', '-OH'],
                parser.parse(seq, show_unmodified_termini=True))
        self.assertEqual(['T', 'E', 'pS', 'T', 'oxM'],
                parser.parse('TEpSToxM', labels=parser.std_labels + ['pS', 'oxM']))
        self.assertEqual(
            [('H-', 'z', 'P'), ('E',), ('P',), ('z', 'T'), ('I',), ('D',), ('z', 'E', '-OH')],
            parser.parse('zPEPzTIDzE', True, True, labels=parser.std_labels + ['z']))

    def test_parse_label_check(self):
        labels = parser.std_labels + ['pS']
        for split in (False, True):
            with self.assertRaises(PyteomicsError):
                parser.parse('PEPTIDEB', split=split, labels=labels)
            with self.assertRaises(PyteomicsError):
                parser.parse('PEPTIDEoxM', split=split, labels=labels)
            with self.assertRaises(PyteomicsError):
                parser.parse('PEPTIDEpB', split=split, labels=labels, allow_unknown_modifications=True)
            self.assertEqual(8, len(parser.parse('PEPTIDEoxM', split=split, labels=labels, allow_unknown_modifications=True)))
            self.assertEqual(8, len(parser.parse('PEPpSTIDE', split=split, labels=labels)))

    def test_tostring(self):
        for seq in self.simple_sequences:
            self.assertEqual(seq, parser.tostring(parser.parse(seq, labels=uppercase)))
            self.assertEqual(seq, parser.tostring(parser.parse(
                seq, True, True, labels=uppercase), False))

    def test_amino_acid_composition_simple(self):
        for seq in self.simple_sequences:
            comp = parser.amino_acid_composition(seq, labels=uppercase)
            for aa in set(seq):
                self.assertEqual(seq.count(aa), comp[aa])

    def test_amino_acid_composition(self):
        for seq in self.simple_sequences:
            comp = parser.amino_acid_composition(seq, term_aa=True, labels=uppercase)
            comp_default = parser.amino_acid_composition(seq, labels=uppercase)
            self.assertEqual(1, comp['nterm' + seq[0]])
            if len(seq) > 1:
                self.assertEqual(1, comp['cterm' + seq[-1]])
            self.assertEqual(sum(comp_default.values()), sum(comp.values()))

    def test_amino_acid_composition_parsed_sequence_term_aa(self):
        # terminal residues are relabeled and dropped from the plain counts; terminal groups are kept
        parsed = ['H-', 'P', 'E', 'P', 'T', 'I', 'D', 'E', '-OH']
        self.assertEqual(
            parser.amino_acid_composition(parsed, term_aa=True),
            {'H-': 1, 'ntermP': 1, 'E': 1, 'P': 1, 'T': 1, 'I': 1, 'D': 1, 'ctermE': 1, '-OH': 1})

    def test_amino_acid_composition_parsed_sequence(self):
        # a parsed sequence must give the same composition as the string it came from
        for seq in self.simple_sequences:
            for term_aa in (False, True):
                for termini in (False, True):
                    parsed = parser.parse(seq, show_unmodified_termini=termini, labels=uppercase)
                    self.assertEqual(
                        parser.amino_acid_composition(seq, termini, term_aa, labels=uppercase),
                        parser.amino_acid_composition(parsed, termini, term_aa, labels=uppercase))

    def test_amino_acid_composition_does_not_modify_argument(self):
        # the parsed sequence passed in must not be modified, and repeated calls must agree
        for seq in self.simple_sequences:
            for term_aa in (False, True):
                parsed = parser.parse(seq, labels=uppercase)
                original = parsed[:]
                first = parser.amino_acid_composition(parsed, term_aa=term_aa, labels=uppercase)
                self.assertEqual(original, parsed)
                self.assertEqual(first, parser.amino_acid_composition(parsed, term_aa=term_aa, labels=uppercase))

    def test_cleave(self):
        self.assertEqual(parser.xcleave('PEPTIDEKS', parser.expasy_rules['trypsin']), [(0, 'PEPTIDEK'), (8, 'S')])
        self.assertEqual(parser.xcleave('PEPTIDEKS', 'trypsin'), [(0, 'PEPTIDEK'), (8, 'S')])
        self.assertEqual(parser.xcleave('PEPTIDEKS', 'Trypsin'), [(0, 'PEPTIDEK'), (8, 'S')])
        for seq in self.simple_sequences:
            for elem in parser.cleave(
                    seq, 'trypsin', int(random.uniform(1, 10))):
                self.assertIn(elem, seq)
            self.assertTrue(any(elem == seq
                for elem in parser.cleave(seq, parser.expasy_rules['trypsin'], len(seq))))

    def test_icleave_yields_before_scanning_all_sites(self):
        from unittest.mock import patch

        matches = parser.re.finditer('K', 'AKBKC')
        with patch.object(parser.re, 'finditer', return_value=matches):
            peptides = parser.icleave('AKBKC', 'K', regex=True)
            self.assertEqual(next(peptides), (0, 'AK'))
            self.assertEqual(next(matches).end(), 4)

    def test_icleave_missed_cleavage_with_exception(self):
        peptides = parser.icleave('AKCKDKER', 'K', missed_cleavages=1, exception='CK', regex=True)
        self.assertEqual(list(peptides), [
            (0, 'AK'), (0, 'AKCKDK'), (2, 'CKDK'), (2, 'CKDKER'), (6, 'ER')])

    def test_cleave_sites_at_termini(self):
        # Rules that match at the very start or end of the sequence must not
        # produce duplicate peptides when missed cleavages are allowed.
        self.assertEqual(parser.xcleave('MPEPKTIDER', 'Trypsin', 1),
            [(0, 'MPEPK'), (0, 'MPEPKTIDER'), (5, 'TIDER')])
        self.assertEqual(parser.xcleave('MPEPKTIDER', 'Trypsin', 1),
            parser.xcleave('MPEPKTIDER', 'trypsin', 1))
        self.assertEqual(parser.xcleave('AKAK', 'lysc', 2),
            [(0, 'AK'), (0, 'AKAK'), (2, 'AK')])
        self.assertEqual(parser.xcleave('DPEPDTIDE', 'Asp-N', 1),
            [(0, 'DPEP'), (0, 'DPEPDTI'), (4, 'DTI'), (4, 'DTIDE'), (7, 'DE')])
        for rule in ('Trypsin', 'lysc', 'Asp-N'):
            for missed in range(4):
                with self.subTest(rule=rule, missed=missed):
                    result = parser.xcleave('DPEPKTIDEKAK', rule, missed)
                    self.assertEqual(len(result), len(set(result)))
        self.assertEqual(parser.num_sites('PEPTIDEK', 'Trypsin'), 0)
        self.assertEqual(parser.num_sites('DPEPTIE', 'Asp-N'), 0)

    def test_cleave_semi(self):
        self.assertEqual(parser.xcleave('PEPTIDEKS', 'trypsin', semi=True),
            [(0, 'PEPTIDEK'), (0, 'P'), (0, 'PE'), (0, 'PEP'), (0, 'PEPT'), (0, 'PEPTI'), (0, 'PEPTID'), (0, 'PEPTIDE'),
             (1, 'EPTIDEK'), (2, 'PTIDEK'), (3, 'TIDEK'), (4, 'IDEK'), (5, 'DEK'), (6, 'EK'), (7, 'K'), (8, 'S')])
        self.assertEqual(parser.cleave('PEPTIDEKS', parser.expasy_rules['trypsin'], semi=True),
            {'PEPTIDEK', 'P', 'PE', 'PEP', 'PEPT', 'PEPTI', 'PEPTID', 'PEPTIDE', 'EPTIDEK', 'PTIDEK', 'TIDEK', 'IDEK', 'DEK', 'EK', 'K', 'S'})

    def test_cleave_min_length(self):
        for seq in self.simple_sequences:
            ml = random.uniform(1, 5)
            for elem in parser.cleave(
                    seq, parser.expasy_rules['trypsin'], int(random.uniform(1, 10)), ml):
                self.assertTrue(len(elem) >= ml)

    def test_cleave_semi_max_length(self):
        self.assertEqual(
            parser.xcleave('PEPTIDEK', 'trypsin', semi=True,
                          min_length=3, max_length=5),
            [(0, 'PEP'), (0, 'PEPT'), (0, 'PEPTI'),
             (3, 'TIDEK'), (4, 'IDEK'), (5, 'DEK')])

    def test_cleave_semi_length_filter(self):
        sequence = 'PEPTIDEKPEPTIDERAK'
        for missed in (0, 1, 2):
            unfiltered = parser.xcleave(
                sequence, 'trypsin', semi=True, missed_cleavages=missed)
            for minimum, maximum in ((1, 1), (3, 5), (5, 5), (6, 10)):
                with self.subTest(missed=missed, minimum=minimum, maximum=maximum):
                    self.assertEqual(
                        parser.xcleave(sequence, 'trypsin', semi=True,
                                       missed_cleavages=missed,
                                       min_length=minimum, max_length=maximum),
                        [(index, peptide) for index, peptide in unfiltered
                         if minimum <= len(peptide) <= maximum])

    def test_num_sites(self):
        self.assertEqual(parser.num_sites('RKCDE', 'K'), 1)
        self.assertEqual(parser.num_sites('RKCDE', 'E'), 0)
        self.assertEqual(parser.num_sites('RKCDE', 'R'), 1)
        self.assertEqual(parser.num_sites('RKCDE', 'Z'), 0)

    def test_isoforms_simple(self):
        self.assertEqual(
            list(parser.isoforms('PEPTIDE', variable_mods={'xx': ['A', 'B', 'P', 'E']})),
            ['PEPTIDE', 'PEPTIDxxE', 'PExxPTIDE', 'PExxPTIDxxE', 'PxxEPTIDE', 'PxxEPTIDxxE', 'PxxExxPTIDE',
            'PxxExxPTIDxxE', 'xxPEPTIDE', 'xxPEPTIDxxE', 'xxPExxPTIDE', 'xxPExxPTIDxxE', 'xxPxxEPTIDE',
            'xxPxxEPTIDxxE', 'xxPxxExxPTIDE', 'xxPxxExxPTIDxxE'])

    def test_isoforms_fixed_simple(self):
        self.assertEqual(
            list(parser.isoforms('PEPTIDE', fixed_mods={'n-': True, '-c': True, 'x': ['P', 'T']})),
            ['n-xPExPxTIDE-c'])

    def test_isoforms_simple_2(self):
        self.assertEqual(list(parser.isoforms('PEPTIDE', variable_mods={'x': 'T', 'y': 'T'})),
            ['PEPTIDE', 'PEPxTIDE', 'PEPyTIDE'])

    def test_isoforms_universal(self):
        self.assertEqual(set(parser.isoforms('PEPTIDE', variable_mods={'xx-': True})), {'PEPTIDE', 'xx-PEPTIDE'})
        self.assertEqual(set(parser.isoforms('PEPTIDE', variable_mods={'-xx': True})), {'PEPTIDE', 'PEPTIDE-xx'})
        for seq in self.simple_sequences:
            self.assertEqual(sum(1 for _ in parser.isoforms(seq, variable_mods={'x': True})), 2**len(seq))

    def test_isoforms_terminal(self):
        self.assertEqual(set(parser.isoforms('PEPTIDE', variable_mods={'xx': ['ntermP'], 'yy-': 'P'})),
            {'PEPTIDE', 'xxPEPTIDE', 'yy-PEPTIDE', 'yy-xxPEPTIDE'})

    def test_isoforms_len(self):
        for j in range(50):
            L = random.randint(1, 10)
            peptide = ''.join(random.choice(self.labels) for _ in range(L))
            modseqs = list(parser.isoforms(peptide, variable_mods=self.potential,
                    fixed_mods=self.constant, labels=self.labels))
            pp = parser.parse(peptide, labels=self.extlabels)
            N = (pp[0] == 'N') + (pp[-1] == 'C')
            for p in modseqs:
                self.assertEqual(len(pp), parser.length(p, labels=self.extlabels))
            self.assertEqual(len(modseqs), (3 ** pp.count('A')) * (2 ** (pp.count('X') + pp.count('C') + N)))

    def test_isoforms_maxmods(self):
        for j in range(50):
            L = random.randint(1, 10)
            M = random.randint(1, 10)
            peptide = ''.join([random.choice(self.labels) for _ in range(L)])
            modseqs = parser.isoforms(peptide, variable_mods=self.potential,
                    labels=self.labels, max_mods=M, format='split')
            pp = parser.parse(peptide, labels=self.extlabels, split=True)
            for ms in modseqs:
                self.assertEqual(len(pp), len(ms))
                self.assertLessEqual(sum(i != j for i, j in zip(pp, ms)), M)

    def test_fast_valid(self):
        for j in range(50):
            L = random.randint(1, 10)
            peptide = ''.join([random.choice(self.labels) for _ in range(L)])
            self.assertTrue(parser.fast_valid(peptide, labels=self.labels))
            self.assertTrue(parser.valid(peptide, labels=self.labels))
            self.assertTrue(parser.valid(peptide))
            for aa in set(peptide):
                bad = peptide.replace(aa, 'Z')
                self.assertFalse(parser.fast_valid(bad, labels=self.labels))
                self.assertFalse(parser.valid(bad, labels=self.labels))

    def test_valid(self):
        for j in range(50):
            L = random.randint(1, 10)
            peptide = ''.join([random.choice(self.labels) for _ in range(L)])
            modseqs = parser.isoforms(peptide, variable_mods=self.potential,
                    fixed_mods=self.constant, labels=self.labels)
            self.assertFalse(parser.valid('H-' + peptide, labels=self.labels))
            for s in modseqs:
                self.assertTrue(parser.valid(s, labels=self.extlabels))
                for aa in set(peptide):
                    bad = s.replace(aa, 'Z')
                    self.assertFalse(parser.fast_valid(bad, labels=self.labels))
                    self.assertFalse(parser.valid(bad, labels=self.labels))

    def test_coverage_mask(self):
        protein = 'PEPTIDES'
        peptides = ['PEP', 'EPT']
        mask = parser.coverage_mask(protein, peptides)
        expected_mask = np.array([1, 2, 2, 1, 0, 0, 0, 0], dtype=np.int8)
        np.testing.assert_array_equal(mask, expected_mask)

    def test_coverage_mask_overlapping_and_repeated(self):
        np.testing.assert_array_equal(parser.coverage_mask('AAAA', ['AA']), [1, 2, 2, 1])
        np.testing.assert_array_equal(
            parser.coverage_mask('PEPTIDEPEP', ['PEP', 'PEP']), [2, 2, 2, 0, 0, 0, 0, 2, 2, 2])

    def test_coverage_mask_no_match(self):
        np.testing.assert_array_equal(parser.coverage_mask('PEPTIDES', ['', 'XYZ']), np.zeros(8))
        self.assertEqual(parser.coverage_mask('', ['PEP']).shape, (0,))

    def test_coverage(self):
        protein = 'PEPTIDES'
        peptides = ['PEP', 'EPT']
        cov = parser.coverage(protein, peptides)
        self.assertAlmostEqual(cov, 0.5)

    def test_coverage_strip(self):
        protein = 'PEPTIDES'
        peptides = ['pPEP', 'Ac-EphosphoPT-OH']
        cov = parser.coverage(protein, peptides, fast=False)
        self.assertAlmostEqual(cov, 0.5)

    def test_strip(self):
        inputs = [
            'Ac-oxMYPEPTIDE-OH',
            ['Ac-', 'oxM', 'Y', 'P', 'E', 'pP', 'T', 'I', 'D', 'E', '-OH'],
            [('Ac-', 'ox', 'M'), ('Y',), ('P',), ('E',), ('p', 'P'), ('T',), ('I',), ('D',), ('E', '-OH')],
            proforma.ProForma.parse('[Acetyl]-M[Oxidation]YPEPTIDE-[Amidated]')
        ]
        for seq in inputs:
            with self.subTest(seq=seq):
                self.assertEqual(parser.strip(seq), 'MYPEPTIDE')



if __name__ == '__main__':
    import doctest
    doctest.testmod(parser)
    unittest.main()
