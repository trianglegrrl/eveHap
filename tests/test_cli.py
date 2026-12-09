"""Tests for the CLI --tree-type option."""

import pytest
from click.testing import CliRunner

from evehap.cli import classify
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd


class TestTreeTypeOption:
    """Tests for the --tree-type CLI option (default rcrs)."""

    @pytest.fixture
    def runner(self):
        """Create CLI test runner."""
        return CliRunner()

    @pytest.fixture
    def sample_bam(self, tmp_path):
        """Create a minimal test BAM file path.

        Note: For these CLI tests, we just need the path to exist.
        The actual file content doesn't matter since we're testing
        argument validation, not classification.
        """
        # Create a placeholder file
        bam_path = tmp_path / "test.bam"
        bam_path.touch()
        return str(bam_path)

    @pytest.mark.parametrize("name", ["H1", "U5b1b1a"])
    def test_tree_type_defaults_to_rcrs(self, runner, tmp_path, name):
        """Without --tree-type the bundled rCRS tree is used (TASKS.md D1)."""
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", name))]))
        default = runner.invoke(classify, [hsd])
        explicit = runner.invoke(classify, [hsd, "--tree-type", "rcrs"])
        assert default.exit_code == 0, default.output
        assert default.stdout == explicit.stdout
        assert default.stderr == explicit.stderr
        assert "Tree type: rcrs (" in default.stderr
        assert f"\t{name}\t" in default.stdout

    def test_tree_type_rsrs_is_not_the_default(self, runner, tmp_path):
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rsrs", "L0d1"))]))
        result = runner.invoke(classify, [hsd, "--tree-type", "rsrs"])
        assert "Tree type: rsrs (" in result.stderr
        assert "Tree type: rsrs" not in runner.invoke(classify, [hsd]).stderr

    def test_help_says_rcrs_is_the_default(self, runner):
        result = runner.invoke(classify, ["--help"])
        assert "[default: rcrs]" in result.output
        assert "REQUIRED" not in result.output

    @pytest.mark.parametrize("tree_type, name", [("rcrs", "H1"), ("rsrs", "L0d1")])
    def test_tree_type_classifies_on_that_tree(self, runner, tmp_path, tree_type, name):
        """--tree-type rcrs and rsrs each load their bundled tree and call on it."""
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype(tree_type, name))]))
        result = runner.invoke(classify, [hsd, "--tree-type", tree_type])
        assert result.exit_code == 0, result.output
        assert f"Tree type: {tree_type} (" in result.stderr
        assert f"\t{name}\t" in result.stdout

    def test_tree_type_invalid_rejected(self, runner, tmp_path):
        """An unknown --tree-type is a usage error (exit 2) naming the choices."""
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "H1"))]))
        result = runner.invoke(classify, [hsd, "--tree-type", "invalid"])
        assert result.exit_code == 2
        assert (
            "Invalid value for '--tree-type': 'invalid' is not one of 'rcrs', 'rsrs', 'mitoleaf'."
            in result.output
        )

    @pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
    def test_reference_defaults_to_the_bundled_rcrs(self, runner, tmp_path, tree_type):
        """Without --reference, both trees use the bundled rCRS FASTA."""
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype(tree_type, "H1"))]))
        result = runner.invoke(classify, [hsd, "--tree-type", tree_type])
        assert result.exit_code == 0, result.output
        assert "Using reference: rCRS.fasta" in result.stderr.splitlines()
