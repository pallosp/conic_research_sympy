"""pydoc-markdown plugins for `type` statements and generic functions.

pydoc-markdown's built-in loader skips `type` statements and drops the type
parameters of generic functions.
"""

import dataclasses
from typing import TYPE_CHECKING, override
from unittest.mock import patch

import black
import docspec_python
from black.mode import TargetVersion
from blib2to3.pygram import python_symbols as syms
from docspec import Class, Function, Indirection, Module, Variable
from pydoc_markdown.contrib.loaders.python import PythonLoader
from pydoc_markdown.contrib.renderers.markdown import MarkdownRenderer

if TYPE_CHECKING:
    from collections.abc import Iterable

    from blib2to3.pytree import NL, Node
    from docspec import Decoration

type _Member = Variable | Function | Class | Module | Indirection


@dataclasses.dataclass
class _GenericFunction(Function):
    type_params: str = ""


class _Parser(docspec_python.Parser):
    @override
    def parse_declaration(
        self,
        parent: NL,
        node: NL,
        decorations: list[Decoration] | None = None,
    ) -> _Member | list[_Member] | None:
        stmt = node.children[0] if node.type == syms.simple_stmt else None
        if stmt is None or stmt.type != syms.type_stmt:
            return super().parse_declaration(parent, node, decorations)
        # Children: `type`, name, optional type parameters, `=`, value.
        children = stmt.children
        return Variable(
            name=self.nodes_to_string(children[1:2]),
            location=self.location_from(stmt),
            docstring=self.get_statement_docstring(stmt),
            datatype=None,
            value=self.nodes_to_string(children[-1:]),
        )

    @override
    def parse_funcdef(
        self,
        parent: Node,
        node: Node,
        is_async: bool,
        decorations: list[Decoration] | None,
    ) -> Function:
        func = super().parse_funcdef(parent, node, is_async, decorations)
        # Children: `def`, name, optional type parameters, parameters, ...
        type_params = node.children[2]
        if type_params.type != syms.typeparams:
            return func
        fields = {f.name: getattr(func, f.name) for f in dataclasses.fields(func)}
        return _GenericFunction(
            **fields,
            type_params=self.nodes_to_string([type_params]).strip(),
        )


class TypeParamsPythonLoader(PythonLoader):
    """`PythonLoader` that understands type parameter syntax."""

    @override
    def load(self) -> Iterable[Module]:
        # parse_python_module looks the parser up by this name.
        with patch.object(docspec_python, "Parser", _Parser):
            return list(super().load())


class TypeParamsMarkdownRenderer(MarkdownRenderer):
    """`MarkdownRenderer` that shows the type parameters of generic functions."""

    @override
    def _format_function_signature(
        self,
        func: Function,
        override_name: str | None = None,
        add_method_bar: bool = True,
    ) -> str:
        if isinstance(func, _GenericFunction):
            override_name = (override_name or func.name) + func.type_params
        return super()._format_function_signature(func, override_name, add_method_bar)

    @override
    def _yapf_code(self, code: str) -> str:
        # yapf can't parse type parameters.
        if not self.format_code:
            return code
        mode = black.Mode(target_versions={TargetVersion.PY314})
        return black.format_str(code, mode=mode)
