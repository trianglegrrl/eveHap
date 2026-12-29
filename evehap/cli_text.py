"""The help texts of ``evehap classify`` and ``info`` (moved from ``evehap.cli``, TASKS.md I4)."""

#: --reference's help, on classify and info
REFERENCE_HELP = (
    "Deprecated, to be removed in 2.0: it changes nothing, as every input is read, and a "
    "CRAM decoded, with the bundled rCRS. A FASTA given must hold the rCRS (alone, among "
    "other sequences as chrM or MT, or elongated as CircularMapper writes it), else exit 2. "
    "rcrs names the bundled rCRS"
)


#: Printed when --reference is given, under -q too: it is a warning, not progress
REFERENCE_DEPRECATED = (
    "Warning: --reference is deprecated and will be removed in 2.0: every input is read "
    "against the bundled rCRS (CRAM too), so it changes nothing; leave it out"
)


#: ``evehap classify --help``, kept out of the function so that it stays short
CLASSIFY_HELP = """Classify the mtDNA haplogroup of each sample.

    --tree-type chooses the tree:

    \b
      - rcrs (default): PhyloTree 17 Forensic Update, rooted at rCRS, as in
        Haplogrep 3
      - rsrs: PhyloTree Build 17, rooted at RSRS
      - rcrs17: PhyloTree Build 17, rooted at rCRS
      - mitoleaf: a mitoLeaf JSON tree, weighted by its own counts: the --tree
        file, or without --tree the pinned tree in the data directory
        (evehap download fetches it). A .json --tree is read as mitoleaf
        when --tree-type is not given

    Examples:

    \b
        # Modern DNA, the rCRS tree
        evehap classify sample.bam

    \b
        # Ancient DNA, the RSRS tree, damage filtering
        evehap classify ancient.bam --tree-type rsrs --damage-filter

    \b
        # One sample of a multi-sample VCF
        evehap classify population.vcf.gz --sample-id NA12878

    \b
        # A custom PhyloTree XML tree, scored with the rcrs weights
        evehap classify sample.bam --tree ./custom_tree.xml

    Every sample of every input gets a row. status is ok when the sample was
    classified (an NA call counts) and error when the input or sample could not be
    read or classified; error then says why. tree names the tree: rcrs, rsrs, or
    the --tree path as given.

    score (confidence in JSON) is in [0, 1] and is not a probability. It is the
    Kulczynski similarity of the sample to the call, or, for a call backed off to an
    ancestor, the share of the call's own observed branch sites seen as expected;
    below 50% coverage it is scaled down. quality is read from the printed score: high at 0.9
    or more, medium at 0.7 or more, low below. A backed-off call, a root partly
    shown, or a call resting only on hotspot sites scores at most 0.899 and is never
    high. call_status and the path_ and branch_ counts say what the call rests on.
    coverage is the share of the 16,569 rCRS positions the input gives a base or
    deletion for. It is empty for a plain VCF, which does not say; a gVCF's
    reference blocks, or --callable-bed, measure it.

    In an HSD file a line starting with # is a comment, so a sample id must not
    start with #.

    \b
    Exit codes:
      0    every input and sample classified (an NA call is classified)
      1    at least one input or sample could not be read or classified, or an
           unexpected error (evehap --debug classify ... prints its traceback)
      2    usage error, among them an input path that does not exist or cannot
           be read
      3    the tree or the reference cannot be found or read
      130  interrupted
      141  the output pipe was closed early (as by | head)
"""

#: ``evehap download --help`` (TASKS.md H11); ``\b`` keeps a block's lines as written
DOWNLOAD_HELP = """Download the mitoLeaf tree and its tables, or another tree.

Without --outdir the files go to the data directory ($EVEHAP_DATA_DIR, else
~/.local/share/evehap), where classify finds a tree by name. By default each file comes
from the mitoLeaf GitHub repository at one commit and must have the sha256 and size
eveHap records for it. --tree-version fetches the tree of another mitoLeaf commit, and
--url a tree file from anywhere: neither is verified unless --sha256 is given, each is
saved with a manifest of its source and sha256, and a tree other than the pinned one can
move calls. The rCRS and RSRS reference sequences are bundled, not downloaded (evehap
version shows where). Exits 1 if any download fails; the other resources are still
downloaded.

\b
Examples:
    evehap download
    evehap download --outdir ./evehap_data/ --resource mitoleaf-tree
    evehap download --check-updates
    evehap download --tree-version latest
    evehap download --url https://example.org/tree.zip --sha256 HEX
    evehap download --list

\b
Then use with classify:
    evehap classify sample.bam --tree-type mitoleaf
    evehap classify sample.bam --tree-type mitoleaf --tree ./evehap_data/mitoleaf_tree.json
    evehap classify sample.bam --tree tree.xml --tree-type rcrs
"""
