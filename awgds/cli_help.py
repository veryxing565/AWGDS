"""A consistent help layout for the main command and the two subcommands."""

import argparse

from . import __version__


class CommandParser(argparse.ArgumentParser):
    def __init__(self, *, examples=(), **kwargs):
        super().__init__(add_help=False, allow_abbrev=False, formatter_class=argparse.RawDescriptionHelpFormatter, **kwargs)
        self.examples = examples

    def format_help(self):
        examples = "\n".join(f"  {command}" for command in self.examples)
        usage = self.format_usage().rstrip()
        common = """  -h, --help           Show this help and exit
  --version            Show version and exit"""
        if self.prog == "awgds plot":
            inputs = """  ORTHOFINDER          OrthoFinder results directory
  AWGDS                AWGDS results directory"""
            options = common
        else:
            inputs = ("""  GFFS                 Directory containing one GFF file per species.
                       Each GFF file must match the protein FASTA file
                       used for that species in OrthoFinder.
  RESULTS              OrthoFinder Results_* directory""" if self.prog == "awgds" else
                      "  RUN                  AWGDS results saved with --keep-work")
            chrom = "-c TSV" if self.prog == "awgds" else "--chromosome-info"
            options = f"""  -o, --outdir DIR     Output directory (required, new or empty)
  {chrom:<21}Chromosome list (species, seqid, optional label)
  -t, --threads N      Maximum threads (default: up to 8)
  --keep-work          Keep intermediate files and logs
""" + common
        prefix = f"Examples\n{examples}\n\n" if examples else ""
        return f"{prefix}{usage}\n\nInputs\n{inputs}\n\nOptions\n{options}\n"

    def general_options(self):
        group = self.add_argument_group("General options")
        group.add_argument("-h", "--help", action="help", help="show this help and exit")
        group.add_argument("--version", action="version", version=f"AWGDS {__version__}",
                           help="show the AWGDS version and exit")
        return group
