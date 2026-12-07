"""Short usage and examples shared by the observation commands."""
import argparse
import sys


class ObservationParser(argparse.ArgumentParser):
    def __init__(self, *, description, example, usage='%(prog)s DATE [options]'):
        super().__init__(description=description, usage=usage, epilog=f'Example: {example}')
        self.help_command = f'{example.split(maxsplit=1)[0]} -h'

    def parse_args(self, args=None, namespace=None):
        args = sys.argv[1:] if args is None else args
        if not args:
            self.error('Enter an observation date, for example 261006.')
        return super().parse_args(args, namespace)

    def error(self, message):
        super().error(f'{message}\nFrom codes/, run {self.help_command} for examples and options.')
