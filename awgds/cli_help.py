"""A consistent help layout for the main command and the two subcommands."""

import argparse

from . import __version__


class CommandParser(argparse.ArgumentParser):
    def __init__(self, *, examples, **kwargs):
        super().__init__(add_help=False, formatter_class=argparse.RawDescriptionHelpFormatter, **kwargs)
        self.examples = examples

    def format_help(self):
        examples = "\n".join(f"  {command}" for command in self.examples)
        return f"Examples\n{examples}\n\n{super().format_help()}"

    def general_options(self):
        group = self.add_argument_group("General options")
        group.add_argument("-h", "--help", action="help", help="show this help and exit")
        group.add_argument("--version", action="version", version=f"AWGDS {__version__}",
                           help="show the AWGDS version and exit")
        return group
