"""test_specks.py
Small checks of random seeds, gene tree divergence times, and what SpecKS prints.
Run from the SpecKS folder, in the specks_env environment:
    python3 -m unittest discover tests
Only the last test needs PAML, and it is skipped if PAML is not installed.
"""
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

SPECKS_FOLDER = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, SPECKS_FOLDER)
from pipeline_modules import gene_tree_maker

GENE_TREES_ONLY = 2
BEFORE_PAML = 4
EVERYTHING = 999

CONFIG = """<?xml version="1.0" encoding="UTF-8"?>
<metadata>
    <Paths>
        <output_folder_root>{folder}/out</output_folder_root>
    </Paths>
    <SpeciesTree>
        <polyploid>
            <name>Allo</name>
            <DIV_time_MYA>20</DIV_time_MYA>
            <WGD_time_MYA>10</WGD_time_MYA>
            <gene_div_time_distribution_parameters>{distribution}</gene_div_time_distribution_parameters>
        </polyploid>
        <full_sim_time>200</full_sim_time>
    </SpeciesTree>
    <GeneTree>
        <mean_gene_birth_rate_GpMY>0.02</mean_gene_birth_rate_GpMY>
        <SSD_half_life_MY>4</SSD_half_life_MY>
        <WGD_half_life_MY>31</WGD_half_life_MY>
        <num_gene_trees_per_species_tree>{num_gene_trees}</num_gene_trees_per_species_tree>
        {recenter}
    </GeneTree>
    <SequenceEvolution>
        <num_replicates_per_gene_tree>1</num_replicates_per_gene_tree>
        <num_codons>100</num_codons>
        <Ks_per_Myr>0.01</Ks_per_Myr>
        <per_site_evolutionary_distance>0.01268182</per_site_evolutionary_distance>
        <evolver_random_seed>43</evolver_random_seed>
    </SequenceEvolution>
    <StopAtStep>{stop_at_step}</StopAtStep>
    <LogFileName>log.txt</LogFileName>
    <IncludeVisuals>False</IncludeVisuals>
    {seed}
</metadata>
"""


class Run:
    """One run of SpecKS in its own temporary folder, and what it wrote"""

    def __init__(self, seed=175, distribution="expon,0,5", recenter=None, num_gene_trees=20,
                 stop_at_step=GENE_TREES_ONLY, extra_environment=None):
        with tempfile.TemporaryDirectory() as folder:
            config_file = os.path.join(folder, "config.xml")
            with open(config_file, "w") as f:
                f.write(CONFIG.format(
                    folder=folder, distribution=distribution, num_gene_trees=num_gene_trees, stop_at_step=stop_at_step,
                    seed="" if seed is None else "<SpecKS_random_seed>%d</SpecKS_random_seed>" % seed,
                    recenter="" if recenter is None else
                    "<recenter_gene_divergence>%s</recenter_gene_divergence>" % recenter))
            result = subprocess.run([sys.executable, os.path.join(SPECKS_FOLDER, "SpecKS.py"), config_file],
                                    cwd=folder, env={**os.environ, **(extra_environment or {})},
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            if result.returncode != 0:
                raise RuntimeError("SpecKS failed:\n" + result.stdout[-3000:])
            self.printed = result.stdout
            self.log = self.read(folder, "*log.txt")
            self.variations = [float(v) for v in self.read(folder, "*/*/variations_in_div_time.txt").split()]
            self.gene_trees = self.read(folder, "*/*/gene_trees_with_*_div_time.txt")
            self.ks = {}
            for line in self.read(folder, "Allo/8_final_results/Allo_ML_rep0_Ks_by_GeneTree.csv").splitlines()[2:]:
                fields = line.split(",")
                self.ks.setdefault((fields[0], fields[1]), []).append(float(fields[2]))

    @staticmethod
    def read(folder, pattern):
        text = ""
        for path in sorted(glob.glob(os.path.join(folder, "out_*", pattern))):
            with open(path) as f:
                text += f.read()
        return text

    def births_and_losses(self):
        """The log's counts of SSDs born and lost, and the gene trees that lost their WGD duplicate"""
        return re.findall(r"Overall, \d+|\d+ were shed|\d+ were retained|GT loosing WGD duplicates:.*", self.log)


class RandomSeeds(unittest.TestCase):

    def test_same_seed_gives_the_same_genes(self):
        a, b = Run(stop_at_step=BEFORE_PAML), Run(stop_at_step=BEFORE_PAML)
        self.assertEqual(len(a.variations), 20)
        self.assertEqual(a.gene_trees, b.gene_trees)
        self.assertGreater(len(a.births_and_losses()), 0)
        self.assertEqual(a.births_and_losses(), b.births_and_losses())

    def test_another_seed_gives_other_genes(self):
        self.assertNotEqual(Run(seed=1).variations, Run(seed=2).variations)

    def test_default_seed_leaves_the_evolver_seed_alone(self):
        run = Run(seed=None)
        self.assertIn("specks_random_seed set to 84 by default", run.log)
        self.assertIn("evolver_random_seed set to 43 by user", run.log)
        self.assertEqual(run.variations, Run(seed=84).variations)


class GeneTreeDivergenceTimes(unittest.TestCase):

    def test_small_divergence_times_are_not_rounded_away(self):
        variations = Run(distribution="expon,0,0.0002").variations   # Ne = 100, at one generation a year
        self.assertGreater(sum(v > 0 for v in variations), 15)

    def test_recentering_shifts_a_lognormal_by_its_mode(self):
        lognormal = "lognorm,0.5,5.27"
        default, on, off = [Run(distribution=lognormal, recenter=r).variations for r in (None, "True", "False")]
        self.assertEqual(default, on)
        shifts = [b - a for a, b in zip(on, off)]
        for shift in shifts:
            self.assertAlmostEqual(shift, 4.1, places=4)   # exp(ln 5.27 - 0.5^2) = 4.104, on a grid of 0.1
        self.assertGreater(min(off), 0)

    def test_recentering_leaves_an_exponential_alone(self):
        self.assertEqual(Run(recenter="True").variations, Run(recenter="False").variations)

    def test_gene_tree_names_are_padded(self):
        names = gene_tree_maker.get_gt_index_format
        self.assertEqual(names(5).format(4), "4")
        self.assertEqual(names(1000).format(4), "0004")


class Privacy(unittest.TestCase):

    def test_environment_is_not_printed_or_logged(self):
        run = Run(extra_environment={"SPECKS_TEST_TOKEN": "not-for-the-log"})
        self.assertIn("Config file:", run.printed)
        # not assertNotIn, which would print the whole environment if it failed
        self.assertFalse("not-for-the-log" in run.printed + run.log, "SpecKS printed the environment")


@unittest.skipUnless(shutil.which("evolver") and shutil.which("codeml"), "PAML is not installed")
class FullRun(unittest.TestCase):

    def test_same_seed_gives_the_same_ks(self):
        a, b = [Run(num_gene_trees=10, stop_at_step=EVERYTHING).ks for _ in range(2)]
        self.assertGreater(len(a), 0)
        self.assertEqual(a.keys(), b.keys())
        for pair in a:   # codeml starts each fit at a random point, so the last decimal place can differ
            for x, y in zip(sorted(a[pair]), sorted(b[pair])):
                self.assertAlmostEqual(x, y, delta=0.001)


if __name__ == "__main__":
    unittest.main()
