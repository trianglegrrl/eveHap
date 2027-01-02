"""Three published sets of length-variant alignments, for
``tests/test_length_variant_sets.py`` (TASKS.md A39; ``docs/design/fasta-alignment.md``).

None of them was used to make the rule: it was fitted to nothing, and checked against
SWGDAM's 36 examples (``tests/empop_notation_examples.py``). Each miss is named where the
tests count them, with its reason.
"""

#: Huber et al. 2018, section 3.1: the realignments EMPOP made when it moved to SAM 2, as
#: (the earlier notation, the notation EMPOP now writes). Inserted bases are written one
#: token each. The paper's eighth 50-70 row, ``56.1C 58C`` to ``57G 59C 60.1T``, is left
#: out: the two are not the same bases (a misprint for ``57C``). Of 16258 the paper says
#: only that "the same logic" as for ``16183d 16189C`` was applied, "to include 16262del":
#: the spelling of a deleted 16258 that has ``16262d`` is ``16258C 16262d``. Its ``16193T``
#: as ``16191.1C 16192T 16193d`` is left out too: the paper suggests it "for haplogroups
#: where 16192T is a signature mutation", and the rule knows no haplogroup
HUBER_REALIGNMENTS = (
    ("56.1A", "57A 60.1T"),
    ("56.1A 57G", "57A 58G 60.1T"),
    ("56.1G", "57G 60.1T"),
    ("56.1G 58C", "57G 59C 60.1T"),
    ("56.1C", "57C 60.1T"),
    ("56.1C 57G", "57C 58G 60.1T"),
    ("57.1C", "58C 60.1T"),
    ("310.1T 315.1C", "311T 315.1C 315.2C"),
    ("310.1T", "311T 315.1C"),
    ("309.1C 309.2C 309.3T 309.4C 309.5C 315.1C", "309.1C 309.2C 313T 315.1C 315.2C 315.3C 315.4C"),
    ("309.1T 309.2C 315.1C", "312T 315.1C 315.2C 315.3C"),
    ("456T 456.1T", "455.1T 456T"),
    ("961C 965.1C", "960.1C 961C"),
    ("8277C 8278.1C", "8276.1C 8277C"),
    ("16183d 16189C", "16183C 16189C 16193d"),
    ("16258d", "16258C 16262d"),
)
#: The same section's mitotype JQ703076.1, in 50-70, as the paper prints it
HUBER_JQ703076 = "58C 60.1T 60.2T 64d 65d 66T"

#: Bandelt and Parson 2008, Table 1 (pp. 13-15), the phylogenetic column: all 46 profiles,
#: in the table's order, each by its SWGDAM name as printed with the tokens that lie in a
#: window of ``evehap.core.length_variants.WINDOWS`` (the rest of a profile is read base by
#: base and is not this test's matter). An N is an unread base, as the table has it.
#: USA.008.000169 is as printed, without ``16189C``; USA.AFR.000537 is printed ``73``, read
#: here as ``73G``
BANDELT_TABLE_1 = (
    ("USA.CAU.000088", "16189C 73G 315.1C"),
    ("USA.CAU.000642", "16188T 16189C 73G 309.1C 315.1C"),
    ("CHN.ASN.000303", "16182C 16183T 16188T 16189C 16260T 73G 315.1C 523d 524d"),
    ("KOR.ASN.000131", "16182C 16183C 16189C 73G 309.1C 315.1C"),
    ("CHN.ASN.000169", "16188T 16189C 73G 309.1C 315.1C"),
    ("USA.CAU.001450", "16184A 16189C 73G 315.1C"),
    ("USA.CAU.000155", "16186T 16189C 16193d 73G 309.1C 315.1C"),
    ("USA.HIS.000328", "16186T 16189C 16193d 73G 309.1C 315.1C"),
    ("THA.ASN.000057", "16183C 16184A 16189C 73G 309.1C 309.2C 315.1C 523d 524d"),
    ("SKE.AFR.000050", "16184N 16189C 73G 309.1C 315.1C"),
    ("CHN.ASN.000072", "16189C 16190T 16193.1C 16193.2C 73G 309.1C 309.2C 315.1C"),
    ("KOR.ASN.000057", "16189C 16190T 16193.1C 16193.2C 73G 315.1C"),
    ("USA.HIS.000509", "16183C 16189C 16190T 16193.1C 16193.2C 16261T 73G 309.1C 309.2C 315.1C"),
    ("USA.AFR.000213", "16183C 16188T 16189C 16193.1C 73G 309.1C 315.1C"),
    ("USA.AFR.000537", "16183C 16188T 16189C 16193.1C 73G 309.1C 315.1C"),
    ("USA.AFR.000542", "16189C 73G 315.1C"),
    ("USA.154.000067", "16189C 16191.1C 16192T 73G 309.1C 315.1C"),
    ("USA.154.000031", "16189C 16192T 73G 315.1C"),
    ("USA.154.000003", "16189C 16191.1C 16192T 73G 315.1C"),
    ("USA.154.000108", "16189C 16192T 73G 315.1C"),
    ("USA.AFR.000477", "16189C 16191.1C 16192T 73G 315.1C"),
    ("USA.AFR.000905", "16189C 16192T 73G 315.1C"),
    ("USA.AFR.000831", "16179T 16183C 16189C 16191T 16193.1C 73G 309.1C 315.1C 513A 523d 524d"),
    ("USA.AFR.000458", "16179T 16182C 16183C 16187T 16189C 16193d 73G 309.1C 315.1C 513A"),
    ("USA.AFR.000084", "16179T 16183C 16189C 16193.1C 73G 309.1C 315.1C"),
    ("USA.AFR.001199", "16179T 16183C 16189C 73G 309.1C 315.1C 513A 523d 524d"),
    ("USA.AFR.000832", "73G 315.1C 513A 523d 524d"),
    ("USA.AFR.001041", "16264T 73G 309.1C 315.1C 523d 524d"),
    ("USA.HIS.000204", "16182C 16183C 16189C 73G 310C 315d 316d 317d"),
    ("USA.008.000169", "16183C 16193.1C 73G 310C 314d 315d"),
    ("USA.HIS.000134", "16182C 16183C 16189C 73G 310C"),
    ("USA.HIS.000332", "73G 310C 312d 313d 314d 315d"),
    ("USA.CAU000445", "16261T 73G 310.1T 315.1C"),
    ("USA.CAU.000600", "16183C 16189C 16261T 73G 310C 317N"),
    ("CHN.ASN.000451", "16182C 16183C 16189C 16261T 73G 308d 309d 315.1C 523d 524d"),
    ("CHN.ASN.000432", "16183C 16189C 16261T 73G 315.1C 318C 523d 524d"),
    ("CHN.ASN.000439", "16182C 16183C 16189C 16261T 73G 309.1C 315.1C 523d 524d"),
    ("CHN.ASN.000469", "16182C 16183C 16189C 16261T 73G 309.1C 309.2C 315.1C 523d 524d"),
    ("THA.ASN.000021", "16181C 16182C 16183C 16189C 16261T 61A 62A 73G 308d 309d 315.1C 523d 524d"),
    (
        "THA.ASN.000061",
        "16181C 16182C 16183C 16189C 16261T 61A 62A 73G 309.1C 315.1C 514N 523d 524d",
    ),
    (
        "CHN.ASN.000206",
        "16181C 16182C 16183C 16189C 16261T 61A 62A 73G 309.1C 309.2C 309.3C 315.1C 523d 524d",
    ),
    ("CHN.ASN.000241", "16182C 16183C 16189C 16261T 73G 309d 315.1C 523d 524d"),
    ("CHN.ASN.000076", "16185T 16189C 16193d 16260T 73G 247A 249d 309.1C 315.1C"),
    ("CHN.ASN.000061", "16185T 16260T 73G 249d 309.1C 315.1C"),
    ("USA.AFR.000624", "16189C 16192T 73G 247A 249d 315.1C 316A"),
    ("SKE.AFR.000005", "16187T 16189C 73G 247A 315.1C 316A"),
)
