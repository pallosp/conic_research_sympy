import shutil
from textwrap import indent as indent_multiline
from typing import TYPE_CHECKING

from sympy.printing.pretty.pretty import PrettyPrinter

if TYPE_CHECKING:
    from sympy import Basic

HORIZONTAL_LINE = "=" * 88


class _ResearchPrettyPrinter(PrettyPrinter):
    """Pretty printer with a longer implication arrow."""

    def _print_Implies(self, e: Basic, altchar: str | None = None) -> object:  # noqa: N802
        return super()._print_Implies(e, altchar or " ─→ ")


def _pretty_indented(expr: object, indent: int) -> str:
    # Wrap long lines so that they fit the terminal after indentation. SymPy falls
    # back to 80 columns when the terminal width is unknown.
    columns = shutil.get_terminal_size(fallback=(0, 0)).columns or 80
    printer = _ResearchPrettyPrinter({"num_columns": max(columns - indent, 1)})
    return indent_multiline(printer.doprint(expr), " " * indent)


def print_indented(expr: object, *, indent: int = 2) -> None:
    print(_pretty_indented(expr, indent))


def println_indented(expr: object, *, indent: int = 2) -> None:
    print(_pretty_indented(expr, indent) + "\n")
