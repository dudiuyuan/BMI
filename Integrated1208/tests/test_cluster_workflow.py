"""Check the clustering and plotting commands with a small expression table."""

import csv
import subprocess
import sys
import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from algorithm.cluster_plots import plot_clusters

ROOT = Path(__file__).resolve().parents[1]
HEADER = 'gene_id,t0,t5,t20,t30,t60'
ROWS = ['rising,0,,2,3,4', 'falling,4,3,2,1,0', 'flat,2,2,2,2,2',
        'peak,0,2,4,2,0', 'trough,0,-2,-4,-2,0', 'filtered,NA,NA,NA,1,2']
PROFILES = {'rising': [-1.9, -1.4, 0.1, 1.1, 2.1],
            'falling': [2, 1, 0, -1, -2], 'flat': [0, 0, 0, 0, 0],
            'peak': [-1.6, 0.4, 2.4, 0.4, -1.6],
            'trough': [1.6, -0.4, -2.4, -0.4, 1.6]}


def read_table(path):
    with path.open(newline='') as file:
        return list(csv.DictReader(file))


class ClusterWorkflowTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.input = self.folder / 'custom_time_course.csv'
        self.input.write_text('\n'.join([HEADER] + ROWS) + '\n')

    def command(self, *args):
        return subprocess.run([sys.executable, 'run_experiments.py', *map(str, args)],
                              cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()

    def cluster(self, k=2):
        return Path(self.command('cluster', '--input', self.input, '--k', k,
                                 '--method', 'euclidean', '--output', self.folder / 'results'))

    def test_default_output_directories(self):
        import run_experiments

        with patch.object(sys, 'argv', ['run_experiments.py', 'cluster', '--input', str(self.input)]), \
                patch.object(run_experiments, 'run_experiment') as cluster, \
                patch('builtins.print'):
            run_experiments.main()
        self.assertEqual(cluster.call_args.args[3], ROOT / 'results')

        with patch.object(sys, 'argv', ['run_experiments.py', 'synthetic']), \
                patch.object(run_experiments.benchmark, 'run') as benchmark:
            run_experiments.main()
        output = benchmark.call_args.args[0].output
        self.assertEqual(output.parent, ROOT / 'benchmarks/results')
        self.assertTrue(output.name.startswith('run_'))

    def test_cluster_output_and_run_names(self):
        first = self.cluster()
        second = self.cluster()
        self.assertNotEqual(first.parent, second.parent)
        self.assertTrue(first.parent.name.startswith('custom_time_course_euclidean_k2_s42_'))
        self.assertEqual([p.name for p in first.parent.iterdir()], ['clusters.csv'])
        self.assertEqual(first.read_bytes(), second.read_bytes())
        rows = read_table(first)
        self.assertEqual(list(rows[0]), ['gene_id', 'cluster', 'is_medoid'])
        self.assertEqual([row['gene_id'] for row in rows], list(PROFILES))
        medoids = Counter(row['cluster'] for row in rows if row['is_medoid'] == '1')
        self.assertEqual(dict(medoids), {'0': 1, '1': 1})

    def test_plot_joins_by_gene_id_without_reclustering(self):
        result = self.cluster()
        before = result.read_bytes()
        self.input.write_text('\n'.join([HEADER] + list(reversed(ROWS))) + '\n')
        with patch('benchmarks.benchmark.calculate_distances') as distances, \
                patch('algorithm.k_medoids.k_medoids') as clustering:
            image = plot_clusters(self.input, result.parent)
            distances.assert_not_called()
            clustering.assert_not_called()
        self.assertEqual(result.read_bytes(), before)
        self.assertEqual(image, result.parent / 'cluster_profiles.png')
        self.assertEqual({p.name for p in result.parent.iterdir()},
                         {'clusters.csv', 'cluster_profiles.csv', 'cluster_profiles.png'})
        assignments = read_table(result)
        sizes = Counter(row['cluster'] for row in assignments)
        medoids = {row['cluster']: row['gene_id'] for row in assignments if row['is_medoid'] == '1'}
        for profile in read_table(result.parent / 'cluster_profiles.csv'):
            gene = medoids[profile['cluster']]
            self.assertEqual(profile['medoid_gene_id'], gene)
            self.assertEqual(int(profile['n_genes']), sizes[profile['cluster']])
            for time, value in zip(HEADER.split(',')[1:], PROFILES[gene]):
                self.assertAlmostEqual(float(profile[time]), value)

    def test_plot_command_with_one_and_five_clusters(self):
        from PIL import Image

        for k in (1, 5):
            with self.subTest(k=k):
                result = self.cluster(k)
                image = Path(self.command('plot', '--input', self.input, '--run-dir', result.parent))
                self.assertEqual(len(read_table(result.parent / 'cluster_profiles.csv')), k)
                with Image.open(image) as saved:
                    self.assertEqual(saved.format, 'PNG')
                    saved.verify()


if __name__ == '__main__':
    unittest.main()
