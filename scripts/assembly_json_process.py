#!/usr/bin/env python3
import json, csv,sys, re
import argparse
import hashlib
def sanitize_folder_name(name):
    """Canonical filesystem-safe assembly folder name.

    This is the SINGLE source of truth for turning an ``${ACCESSION}_${ASM_NAME}``
    string into the on-disk directory name. Anything outside [A-Za-z0-9._-] (most
    importantly '#', but also spaces, commas, slashes, parens, etc.) becomes '_';
    runs of '_' are collapsed and leading/trailing '_' trimmed. '.' and '-' are
    kept because they are filesystem-safe and appear in real accessions/asm names
    (e.g. GCA_026170115.1, HCTi.v1.0). Downstream paths are built from this value
    (carried as the ASM_FOLDER column and copied into ASM_ACCESSION by
    add_taxonomy.py), so changing the rule here changes it everywhere.
    """
    name = re.sub(r'[^A-Za-z0-9._-]+', '_', name)
    name = re.sub(r'_+', '_', name).strip('_')
    return name


# Sequence-file extensions and assembler/processing qualifiers that occasionally
# leak into NCBI's assembly_name (e.g. "MyGenome.fasta", "MyGenome.final.scaffolds",
# "MyGenome.nr.fa", "MyGenome.clean", "MyGenome.embl.gz"); stripped from both
# ASM_NAME and the folder name so neither is named like a file. The qualifier
# group repeats so chains like ".final.scaffolds" or ".contigs.clean" all go.
_SEQ_EXT_RE = re.compile(
    r'(?:\.(?:final|scaffolds|contigs|clean|CLC|nr))*'
    r'(?:\.(?:fasta|fas|fsa|fna|ffn|frn|mfa|fa|seq|embl))?'
    r'(?:\.(?:gz|bz2|zip|xz))?$',
    re.IGNORECASE)


def strip_seq_extension(name):
    """Drop a trailing sequence-file extension or assembler/processing qualifier
    (.fasta/.fna/.fa/.embl/..., .final.scaffolds, .contigs, .clean, .CLC, .nr,
    optionally .gz-style compressed) from an assembly name."""
    return _SEQ_EXT_RE.sub('', name)


# After stripping, a legitimate trailing dotted suffix should look like an
# assembly version: ".1" / ".10" (\.\d+) or ".v1.0" (\.v[\d.]+). Anything else
# (e.g. ".spades", ".v2_final") is probably a new file extension we don't yet
# strip, so warn so it can be added to _SEQ_EXT_RE.
_VERSION_RE = re.compile(r'(?:\.\d+|\.v[\d.]+)$', re.IGNORECASE)


def warn_if_unknown_extension(name, accession=""):
    """Emit a stderr warning when ``name`` ends in a dotted suffix that isn't a
    recognized version token, hinting that a new extension should be stripped."""
    if re.search(r'\.[^.]+$', name) and not _VERSION_RE.search(name):
        print("WARNING: {} assembly_name '{}' has an unrecognized trailing "
              "extension (not .<digits> or .v<digits>); consider adding it to "
              "_SEQ_EXT_RE".format(accession or '?', name), file=sys.stderr)


def sanitize_name(name):
    """Normalize biological names: remove nomenclatural suffixes, replace brackets/parens with underscores, and replace commas with underscores."""
    name = name.strip()
    name = re.sub(r'\s*\(nom\.\s*inval\.\)', '', name)
    name = re.sub(r'\[([^\]]*)\]', r'_\1_', name)
    name = re.sub(r'\(([^)]+)\)', r' \1 ', name)
    name = re.sub(r'\/','-', name)
    # replace any remaining commas (e.g. "CRUB 1588,7") so they don't end up
    # quoted in the output CSV; ", " between multiple strains is converted to
    # ";" before this is called.
    name = re.sub(r',', '_', name)
    name = re.sub(r'\s+', ' ', name).strip()
    name = re.sub(r'_+', '_', name)
    return name
#.strip('_')

# Manual overrides for the (species, strain) dedup below: maps the accession to
# SUPPRESS -> the accession to KEEP when both share the same species+strain key.
# Needed when the same strain has multiple GenBank assemblies and the win-by-
# JSON-order (or GCF_-over-GCA_) default picks the wrong one. Example: B.
# salamandrivorans AMFP14/2 has two assemblies (ASM2155665v1 N50=27,733 vs the
# much better ASM2155666v1 with N50=122,518; the latter must win regardless of
# the order NCBI lists them). Entries are keyed by accession, so they can be
# listed in any order and either may appear first in the JSON.
SUPPRESS_IN_FAVOR_OF = {
    # B. salamandrivorans AMFP14/2: GCA_021556655.1 (ASM2155665v1) -> GCA_021556665.1 (ASM2155666v1)
    "GCA_021556655.1": "GCA_021556665.1",
}

# New assemblies of a strain whose old GCF_ record is also kept in the master
# list. Each gets its own dedup key (the accession is added to the key), so the
# GCF_ winner rule does not drop it. Only these accessions are affected.
#   GCA_056248035.1 Pb18 (PRJNA1417289, SAMN54992056) vs GCF_000150735.1 (SAMN02953720)
#   GCA_056247775.1 Pb01 (PRJNA1417289, SAMN54992064) vs GCF_000150705.2 (SAMN02953719)
KEEP_ALONGSIDE_GCF = {
    "GCA_056248035.1",
    "GCA_056247775.1",
}


def preferred_winner(prev_row, new_row):
    """Resolve SUPPRESS_IN_FAVOR_OF between two candidate rows for the same key.

    Returns the winning row when the map applies (either the new row replaces
    the previously kept one, or the kept one stays), None when neither accession
    is involved so the caller falls back to the default rule.
    """
    prev_acc, new_acc = prev_row[0], new_row[0]
    if SUPPRESS_IN_FAVOR_OF.get(prev_acc) == new_acc:
        return new_row
    if SUPPRESS_IN_FAVOR_OF.get(new_acc) == prev_acc:
        return prev_row
    return None


def haplotype_role(assembly):
    """'hap1' / 'hap2' for one half of a haplotype-resolved pair, else ''.

    NCBI lists the PARTNER in assembly_info.linked_assemblies, so a record whose
    link says the partner is 'haplotype_2' is itself haplotype 1, and vice versa.
    Principal/alternate pseudohaplotype pairs are not handled here.
    Each haplotype is a separate genome, so the role is part of the dedup key
    below; without it two haplotypes with the same species+strain (usually an
    empty strain) collapse to one row.
    """
    for link in assembly.get('assembly_info', {}).get('linked_assemblies') or []:
        t = link.get('assembly_type')
        if t == 'haplotype_2':
            return 'hap1'
        if t == 'haplotype_1':
            return 'hap2'
    return ''


def iter_reports(text):
    """Yield the records of the top-level "reports" array one at a time.

    json.load() of the full datasets JSON (about 83 MB, 27,000 records) builds
    every record as Python objects at once and needs several times the file size
    in memory. That is enough to be killed on a memory-limited login node. This
    decodes one record at a time, so peak memory is about the size of the file text.
    """
    dec = json.JSONDecoder()
    m = re.search(r'"reports"\s*:\s*\[', text)
    if not m:
        sys.exit('ERROR: no "reports" array in input JSON')
    i = m.end()
    while True:
        while text[i] in ' \n\r\t,':
            i += 1
        if text[i] == ']':
            return
        obj, i = dec.raw_decode(text, i)
        yield obj


parser = argparse.ArgumentParser(description="NCBI Datasets Genomes Process.",
                                 epilog="Generate by running. ./datasets summary genome taxon fungi > ncbi_accessions.json")
parser.add_argument('--infile', dest='infile', default="ncbi_accessions.json",
                    help='NCBI JSON processed from https://www.ncbi.nlm.nih.gov/datasets/docs/command-line-assembly/ datasets')

parser.add_argument('--outfile',dest='outfile',default="ncbi_accessions.csv",
                    help="Output file for NCBI processing")

parser.add_argument('--verbose','-v',dest='verbose',default=False, action='store_true',
                    help="Verbose debugging output")

parser.add_argument('--all-categories', dest='all_categories', default=False, action='store_true',
                    help="Include all assemblies regardless of refseq_category (default: reference genome only)")

parser.add_argument('--dropped-report', dest='dropped_report', default=None,
                    help="Write a TSV of every record the (species, strain, haplotype) dedup dropped, "
                         "with the assembly that won and whether both come from the same BioSample")

args = parser.parse_args()

with open(args.infile, "r",encoding="utf-8") as jsonin, open(args.outfile,"w",newline='') as outcsv:
    jsontext = jsonin.read()
    outcsvtbl = csv.writer(outcsv,dialect="unix",quoting=csv.QUOTE_MINIMAL)
    outcsvtbl.writerow(['ACCESSION','SPECIES','STRAIN','NCBI_TAXID','BIOPROJECT','ASM_LENGTH','N50','ASM_NAME','ASM_FOLDER','HAPLOTYPE'])
    rows = {}
    dropped = []   # (key, loser_row) for every record the dedup below discards
    meta = {}      # accession -> (biosample, is_alternate_pseudohaplotype)

    for assembly in iter_reports(jsontext):
        if args.verbose:
            json_formatted_str = json.dumps(assembly, indent=2)
            print(json_formatted_str)
        category = ''
        if 'refseq_category' in assembly['assembly_info']:
            category = assembly['assembly_info']['refseq_category']

        if not args.all_categories and category != 'reference genome':
            continue

        accession=assembly['accession']
        assembly_name=assembly['assembly_info']['assembly_name']
        # normalize whitespace / commas / slashes / underscores to single _
        assembly_name=re.sub(r'[\s,/_\\]+','_',assembly_name.strip())
        assembly_name=re.sub(r'[()]+','_',assembly_name)
        assembly_name=re.sub(r'_+','_',assembly_name).strip('_')
        # drop trailing sequence/assembler file extensions (e.g.
        # ".final.scaffolds", ".fasta") from ASM_NAME itself, then warn (only
        # with --verbose) if a non-version-like suffix remains (likely a new
        # extension to strip)
        assembly_name=strip_seq_extension(assembly_name)
        if args.verbose:
            warn_if_unknown_extension(assembly_name, accession)

        bioprojects = set()
        bioprojects.add(assembly['assembly_info']['bioproject_accession'])
        if args.verbose:
            print (assembly['assembly_info']['bioproject_lineage'])
        for p in assembly['assembly_info']['bioproject_lineage']:
            for acc in p['bioprojects']:
                bioprojects.add(acc['accession'])
        species = sanitize_name(assembly['organism']["organism_name"])
        if args.verbose:
            print(species)
        strain = ""
        infra = assembly['organism'].get('infraspecific_names', {})
        if 'strain' in infra:
            strain = infra['strain']
        elif 'isolate' in infra:
            strain = infra['isolate']
        strain = sanitize_name(re.sub(r',\s+', ';', strain))
        strain = re.sub(r'\s*\(\s*$', '', strain).strip()
        taxid     = assembly['organism']['tax_id']
        n50       = assembly['assembly_stats']['scaffold_n50']
        seqlength = int(assembly['assembly_stats']['total_sequence_length'])

        # ASM_NAME keeps NCBI's (lightly normalized) name; ASM_FOLDER is the
        # filesystem-safe directory name used for every on-disk path. Strip any
        # trailing sequence-file extension so the folder isn't named like a file.
        asm_folder = sanitize_folder_name(
            "{}_{}".format(accession, strip_seq_extension(assembly_name)))
        hap = haplotype_role(assembly)
        row = [accession, species, strain, taxid,
               ";".join(sorted(bioprojects)), seqlength, n50, assembly_name, asm_folder, hap]
        # prefer GCF_ (RefSeq) over GCA_ when the same species+strain has multiple assemblies.
        # The haplotype role is part of the key so hap1 and hap2 are both kept.
        key = (species, strain, hap) + ((accession,) if accession in KEEP_ALONGSIDE_GCF else ())
        biosample = assembly['assembly_info'].get('biosample')
        biosample = biosample.get('accession', '') if isinstance(biosample, dict) else ''
        alternate = any(l.get('assembly_type') == 'principal_pseudohaplotype_of_diploid'
                        for l in (assembly['assembly_info'].get('linked_assemblies') or []))
        meta[accession] = (biosample, alternate)
        prev = rows.get(key)
        if prev is None:
            rows[key] = row
        else:
            winner = preferred_winner(prev, row)
            if winner is not None:
                loser = row if winner is prev else prev
                rows[key] = winner
            elif accession.startswith("GCF_") and not prev[0].startswith("GCF_"):
                loser = prev
                rows[key] = row
            else:
                loser = row
            dropped.append((key, loser))
        if args.verbose:
            print(rows[key])
    for key in sorted(rows.keys()):
        outcsvtbl.writerow(rows[key])

    if args.dropped_report:
        # The winner of a key can change after a record is dropped, so resolve it at the end.
        with open(args.dropped_report, "w", newline='') as rep:
            w = csv.writer(rep, delimiter='\t', lineterminator='\n')
            w.writerow(['ACCESSION', 'SPECIES', 'STRAIN', 'HAPLOTYPE', 'BIOSAMPLE', 'ASM_NAME',
                        'ASM_LENGTH', 'N50', 'KEPT_ACCESSION', 'KEPT_BIOSAMPLE', 'KEPT_ASM_NAME',
                        'CATEGORY', 'ALTERNATE_PSEUDOHAPLOTYPE'])
            for key, loser in sorted(dropped, key=lambda x: (x[0], x[1][0])):
                kept = rows[key]
                bs, alt = meta[loser[0]]
                kept_bs = meta[kept[0]][0]
                same = bool(bs) and bs == kept_bs
                category = ('empty_strain' if not key[1] else 'named_strain') + \
                           ('|same_biosample' if same else '|different_biosample')
                w.writerow([loser[0], loser[1], loser[2], loser[9], bs, loser[7], loser[5], loser[6],
                            kept[0], kept_bs, kept[7], category, 'yes' if alt else ''])
        print("dropped by dedup: {} records -> {}".format(len(dropped), args.dropped_report),
              file=sys.stderr)
