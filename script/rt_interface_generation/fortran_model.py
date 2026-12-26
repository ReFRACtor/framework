"""The generator's own small model of Fortran source.

This walks the parse tree of fparser.two and keeps only what the wrappers need: modules, derived types with
their components, routines with their arguments, and for each variable its type, kind, character length,
dimensions, intent and initial value. Nothing else in the generator uses the parser.

Fortran ignores case, so names and expressions are lower case here.
"""

import functools
import re

from fparser.common.readfortran import FortranStringReader
from fparser.two import Fortran2003 as f03
from fparser.two.parser import ParserFactory
from fparser.two.utils import walk

_PARSER = ParserFactory().create(std="f2008")

# The *_pars.f90.in files have CMake placeholders (@LIDORT_MAXLAYER@), which are not Fortran. They are
# replaced by a name before parsing, and put back in the initial values.
_PLACEHOLDER_PREFIX = "cmake_placeholder_"


def _text(node):
    """The source text of a node, in lower case except in strings"""
    if node is None:
        return ""
    res = ""
    for part in re.split(r"('(?:[^']|'')*'|\"(?:[^\"]|\"\")*\")", str(node)):
        res += part if part[:1] in ("'", '"') else part.lower()
    return re.sub(_PLACEHOLDER_PREFIX + r"(\w+)", r"@\1@", res)


def _source_spelling(statement, name, init):
    """The initial value of a variable with the spaces it has in the source: fparser prints 2*a as 2 * a"""
    wanted = re.sub(r"\s", "", _text(init))
    line = statement.item.apply_map(statement.item.get_line())
    start = re.search(rf"\b{re.escape(name)}\s*=\s*", line, re.IGNORECASE)
    if start:
        rest = line[start.end():]
        for end in range(len(wanted), len(rest) + 1):
            if re.sub(r"\s", "", _text(rest[:end])) == wanted:
                return _text(rest[:end])
    return _text(init)


def _name(node):
    return str(node).lower()


################################################################################
# Declared types


class TypeDecl:
    """The declared type of a variable. The length and kind are strings, empty when not given."""

    default_kind = 4

    def __init__(self, length="", kind=""):
        self.length = length
        self.kind = kind
        # The name used in type(name); for the other types their kind
        self.name = kind

    def get_kind(self):
        return self.kind or self.default_kind

    def get_length(self):
        return self.length or 1

    def get_bit_size(self):
        return 8 * int(self.length or self.kind or self.default_kind)

    def get_zero_value(self):
        raise NotImplementedError(type(self).__name__)

    def has_zero_value(self):
        return True


class Integer(TypeDecl):
    def get_zero_value(self):
        return f"0_{self.kind}" if self.kind else "0"


class Real(TypeDecl):
    def get_zero_value(self):
        return f"0_{self.kind}" if self.kind else "0.0"


class DoublePrecision(TypeDecl):
    default_kind = 8

    def get_zero_value(self):
        return "0.0D0"


class Logical(TypeDecl):
    def get_zero_value(self):
        return ".FALSE."


class Character(TypeDecl):
    default_kind = 1

    def get_zero_value(self):
        return "''"


class Type(TypeDecl):
    """A derived type, type(name)"""

    def __init__(self, name, module):
        super().__init__()
        self.name = name
        self.module = module

    def get_kind(self):
        raise NotImplementedError("A derived type has no kind")

    def definition(self):
        return self.module.find_type(self.name)

    def has_zero_value(self):
        return self.definition() is not None

    def get_zero_value(self):
        definition = self.definition()
        return "{}({})".format(definition.name,
                           ", ".join(v.typedecl.get_zero_value() for v in definition.variables.values()))


_INTRINSIC_TYPES = {
    "integer": Integer,
    "real": Real,
    "double precision": DoublePrecision,
    "logical": Logical,
    "character": Character,
}


def _make_typedecl(spec, module):
    if isinstance(spec, f03.Declaration_Type_Spec):
        return Type(_name(spec.items[1]), module)
    type_name, selector = spec.items
    type_name = re.sub(r"\s+", " ", type_name.lower())
    if type_name not in _INTRINSIC_TYPES:
        raise NotImplementedError(f"Type not handled: {spec}")
    length, kind = "", ""
    if isinstance(selector, f03.Kind_Selector):
        value = _text(selector.items[1])
        # real*8 gives a length in bytes, real(8) a kind
        if selector.items[0] == "*":
            length = value
        else:
            kind = value
    elif isinstance(selector, f03.Length_Selector):
        length = _text(selector.items[1])
    elif isinstance(selector, f03.Char_Selector):
        length, kind = _text(selector.items[0]), _text(selector.items[1])
    elif selector is not None:
        raise NotImplementedError(f"Selector not handled: {spec}")
    return _INTRINSIC_TYPES[type_name](length, kind)


################################################################################
# Variables


class Variable:
    """A variable, routine argument or component of a derived type"""

    def __init__(self, name, parent, typedecl, dimension=None, intent=None, init=None, is_parameter=False):
        self.name = name
        self.parent = parent
        self.typedecl = typedecl
        # A list with, for each dimension, (size,) or (lower bound, upper bound)
        self.dimension = dimension
        # "in", "out", "inout" or None
        self.intent = intent
        self.init = init
        self.is_parameter = is_parameter

    def is_array(self):
        return bool(self.dimension)

    def get_array_spec(self):
        return self.dimension


def _make_dimension(spec):
    """Bounds of each dimension, from any of fparser's array specification nodes"""
    if spec is None:
        return None
    dims = spec.items if isinstance(spec, (f03.Explicit_Shape_Spec_List, f03.Assumed_Shape_Spec_List,
                                           f03.Deferred_Shape_Spec_List)) else [spec]
    res = []
    for dim in dims:
        if isinstance(dim, f03.Explicit_Shape_Spec):
            lower, upper = dim.items
            res.append((_text(upper),) if lower is None else (_text(lower), _text(upper)))
        else:
            res.append(tuple(part.strip() for part in _text(dim).split(":")))
    return res


def _make_variables(statement, parent, module):
    """The variables of one declaration statement, in order"""
    spec, attributes, entities = statement.items
    dimension = None
    intent = None
    is_parameter = False
    for attr in attributes.items if attributes is not None else []:
        if isinstance(attr, (f03.Dimension_Attr_Spec, f03.Dimension_Component_Attr_Spec)):
            dimension = _make_dimension(attr.items[1])
        elif isinstance(attr, f03.Intent_Attr_Spec):
            intent = _name(attr.items[1]).replace(" ", "")
        elif _name(attr) == "parameter":
            is_parameter = True
    for entity in entities.items:
        name, array_spec, char_length, init = entity.items
        typedecl = _make_typedecl(spec, module)
        if char_length is not None:
            typedecl.length = _text(char_length).lstrip("* ")
        yield Variable(_name(name), parent, typedecl,
                       dimension=_make_dimension(array_spec) or dimension,
                       intent=intent,
                       init=None if init is None else _source_spelling(statement, _name(name), init.items[1]),
                       is_parameter=is_parameter)


################################################################################
# Modules and what is in them


class DerivedType:
    def __init__(self, node, module):
        self.name = _name(walk(node, f03.Derived_Type_Stmt)[0].items[1])
        self.parent = module
        self.source_filename = module.source_filename
        self.uses = []
        # In declaration order
        self.variables = {}
        for statement in walk(node, f03.Data_Component_Def_Stmt):
            for var in _make_variables(statement, self, module):
                self.variables[var.name] = var

    def is_public(self):
        return self.parent.is_public_name(self.name)


class Routine:
    def __init__(self, node, module):
        statement = node.content[0]
        self.name = _name(statement.items[1])
        self.parent = module
        self.source_filename = module.source_filename
        self.uses = []
        self.variables = {}
        arguments = statement.items[2]
        self.args = [_name(a) for a in arguments.items] if arguments is not None else []
        for part in node.content:
            if isinstance(part, f03.Specification_Part):
                self.uses = _use_names(part)
                for statement in part.content:
                    if isinstance(statement, f03.Type_Declaration_Stmt):
                        for var in _make_variables(statement, self, module):
                            self.variables[var.name] = var

    def is_public(self):
        return self.parent.is_public_name(self.name)


def _use_names(specification):
    return [_name(s.items[2]) for s in specification.content if isinstance(s, f03.Use_Stmt)]


class Module:
    def __init__(self, node, source_filename):
        self.name = _name(node.content[0].items[1])
        self.parent = None
        self.source_filename = source_filename
        self.uses = []
        self.variables = {}
        # In declaration order, which matters when a type is used in another
        self.types = {}
        self.routines = {}
        self._default_public = True
        self._access = {}
        for part in node.content:
            if isinstance(part, f03.Specification_Part):
                self._read_specification(part)
            elif isinstance(part, f03.Module_Subprogram_Part):
                for routine in part.content:
                    if isinstance(routine, f03.Subroutine_Subprogram):
                        routine_obj = Routine(routine, self)
                        self.routines[routine_obj.name] = routine_obj

    def _read_specification(self, part):
        self.uses = _use_names(part)
        for statement in part.content:
            if isinstance(statement, f03.Type_Declaration_Stmt):
                for var in _make_variables(statement, self, self):
                    self.variables[var.name] = var
            elif isinstance(statement, f03.Derived_Type_Def):
                type_obj = DerivedType(statement, self)
                self.types[type_obj.name] = type_obj
            elif isinstance(statement, f03.Access_Stmt):
                public = statement.items[0].lower() == "public"
                if statement.items[1] is None:
                    self._default_public = public
                else:
                    names = statement.items[1]
                    for name in getattr(names, "items", [names]) if not isinstance(names, f03.Name) else [names]:
                        self._access[_name(name)] = public

    def is_public_name(self, name):
        return self._access.get(name, self._default_public)

    def find_type(self, name):
        return self.types.get(name)


@functools.cache
def parse_file(filename):
    """Parse a Fortran file, returning a dictionary of its modules by name, in the order of the file"""
    with open(filename, encoding="utf-8", errors="replace") as f:
        source = f.read()
    source = re.sub(r"@(\w+)@", _PLACEHOLDER_PREFIX + r"\1", source)
    # fparser spends most of its time on comment lines
    source = re.sub(r"^[ \t]*!.*\n", "", source, flags=re.MULTILINE)
    tree = _PARSER(FortranStringReader(source, ignore_comments=True))
    modules = [Module(node, filename) for node in tree.content if isinstance(node, f03.Module)]
    return {module.name: module for module in modules}
