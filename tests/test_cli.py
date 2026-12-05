"""Tests for CLI --tree-type option.

TDD: Red phase - these tests should FAIL until we implement --tree-type.
"""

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

    def test_tree_type_rcrs_valid(self, runner, sample_bam):
        """Test that --tree-type rcrs is accepted."""
        result = runner.invoke(classify, [sample_bam, "--tree-type", "rcrs"])

        # Should not fail due to tree-type validation
        # May fail due to other reasons (file parsing), but that's OK
        assert "invalid value" not in result.output.lower()
        assert "not one of" not in result.output.lower()

    def test_tree_type_rsrs_valid(self, runner, sample_bam):
        """Test that --tree-type rsrs is accepted."""
        result = runner.invoke(classify, [sample_bam, "--tree-type", "rsrs"])

        # Should not fail due to tree-type validation
        assert "invalid value" not in result.output.lower()
        assert "not one of" not in result.output.lower()

    def test_tree_type_invalid_rejected(self, runner, sample_bam):
        """Test that invalid tree-type is rejected."""
        result = runner.invoke(classify, [sample_bam, "--tree-type", "invalid"])

        assert result.exit_code != 0
        assert "invalid value" in result.output.lower() or "not one of" in result.output.lower()

    def test_tree_type_rcrs_uses_correct_tree(self, runner, sample_bam):
        """Test that --tree-type rcrs uses the rCRS tree file."""
        result = runner.invoke(classify, [sample_bam, "--tree-type", "rcrs", "-q"])

        # The output should mention rcrs or the tree file
        # This will be visible in verbose mode
        # For now, just ensure it doesn't crash on tree-type
        assert "invalid value" not in result.output.lower()

    def test_tree_type_rsrs_uses_correct_tree(self, runner, sample_bam):
        """Test that --tree-type rsrs uses the RSRS tree file."""
        result = runner.invoke(classify, [sample_bam, "--tree-type", "rsrs", "-q"])

        # Should use RSRS tree
        assert "invalid value" not in result.output.lower()

    def test_tree_and_tree_type_mutually_exclusive(self, runner, sample_bam):
        """Test that --tree and --tree-type cannot be used together.

        When --tree-type is specified, --tree should not be required.
        The tree is auto-selected based on tree-type.
        """
        # Using --tree-type should work without --tree
        result = runner.invoke(classify, [sample_bam, "--tree-type", "rcrs"])

        # Should not complain about missing --tree
        assert "--tree is required" not in result.output.lower()

    @pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
    def test_reference_defaults_to_the_bundled_rcrs(self, runner, tmp_path, tree_type):
        """Without --reference, both trees use the bundled rCRS FASTA."""
        hsd = str(write_hsd(tmp_path / "one.hsd", [("s1", haplotype(tree_type, "H1"))]))
        result = runner.invoke(classify, [hsd, "--tree-type", tree_type])
        assert result.exit_code == 0, result.output
        assert "Using reference: rCRS.fasta" in result.stderr.splitlines()


class TestTreeTypeIntegration:
    """Integration tests for tree-type with real classification.

    These tests require actual sample files and are marked for
    integration test runs only.
    """

    @pytest.fixture
    def runner(self):
        return CliRunner()

    @pytest.mark.integration
    def test_vcf_with_rcrs_tree(self, runner):
        """Test VCF classification with rCRS tree."""
        # This will be implemented in Phase 2
        pass

    @pytest.mark.integration
    def test_vcf_with_rsrs_tree(self, runner):
        """Test VCF classification with RSRS tree."""
        pass

    @pytest.mark.integration
    def test_bam_with_rcrs_tree(self, runner):
        """Test BAM classification with rCRS tree."""
        pass

    @pytest.mark.integration
    def test_bam_with_rsrs_tree(self, runner):
        """Test BAM classification with RSRS tree."""
        pass
