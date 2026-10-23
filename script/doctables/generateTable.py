#!/usr/bin/env nix-shell
#! nix-shell -i python3 -p python3

import sys
import re
import ast
import math
import xml.etree.ElementTree as ET
from pathlib import Path
from pprint import pprint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parameterMap

# parameter declarations of the library, see readParameterTypes
libraryParameters = Path(__file__).resolve().parents[2]/"src"/"case"/"parameters.h"
# speed of sound c_s^2 of the DdQq lattices, see readInvCs2
libraryLattices   = Path(__file__).resolve().parents[2]/"src"/"descriptor"/"definition"/"common.h"

reSimple   = r'myCaseParameters\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reSubgroup = r'myCaseParameters\["[^"]*"\]\s*\["[^"]*"\]\s*\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reLambda   = r'myCaseParametersD?\s*\.\s*(?:template\s+)?set\s*<\s*(?:\w+::)*\w+\s*>\s*\(\s*\[\]\s*\([^)]*\)\s*(?:->\s*[\w:]+\s*)?\{[\s\S]*?\}\s*\)\s*;'
reSetCall  = r'myCaseParametersD?\s*\.\s*(?:template\s+)?set\s*<\s*(?:\w+::)*(\w+)\s*>\s*\('
reXmlFile  = r'"([^"]+\.xml)"'
reXmlName  = r'XMLreader\s+(\w+)'
reStruct   = r'struct\s+(\w+)\s*:\s*(?:public\s+)?(?:descriptors::|fields::)?(?:TYPED_FIELD_BASE\s*<\s*([\w:]+)|TYPED_SCALAR\s*<\s*([\w:]+)|FIELD_BASE\s*<([^<>]*)>|SCALAR)'

# physical constants as defined in src/utilities/physHelpers.h
physConstants = {
    "avogadroNumber":    6.02214076e23,
    "boltzmannConstant": 1.380649e-23,
    "faradayConstant":   96485.33,
    "universalGasConst": 8.31446261815324,
    "elementaryCharge":  1.602177e-19,
}


def main():
    filePath = Path(sys.argv[1]).resolve()
    outPath = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None
    table = generateTable(filePath)
    if table is None:
        print("No parameters found in:", filePath)
        exit()
    print(table)
    writeToFile(table, filePath, outPath)

'''
Returns the parameter table of the example program filePath as markdown, or
None if it sets no parameters. Warnings are printed to stderr. Other scripts,
such as doc/scripts/parameter_tables.py, import this module and call it.
'''
def generateTable(filePath: Path):
    # directory of the example below examples/, for its entries in parameterMap.py
    examplesDir = Path(__file__).resolve().parents[2]/"examples"
    example = filePath.parent.relative_to(examplesDir).as_posix() if examplesDir in filePath.parents else ""
    content = readSources(filePath)

    # Get all simple parameters and their values
    simpleMatch = re.findall(reSimple, content)
    parameters = {}
    for m in simpleMatch:
        #print(m)
        m = m.replace("<","!").replace(">","!").split("!")
        m = [x.strip() for x in m]
        parameter = m[1]
        value = cleanValue(m[2])
        parameters[parameter] = value

    # Get nested parameters and their values
    subgorupMatch = re.findall(reSubgroup, content)
    reGroup = r'\["[^"]+"\]'
    for m in subgorupMatch:
        m = m.split(".",1)
        groups = m[0]
        groups = re.findall(reGroup, groups)
        groups = [x.strip("[]\"") for x in groups]
        paraVal = m[1]
        paraVal = paraVal.replace("<", ",").replace(">", ",").split(",")
        paraVal = [x.strip() for x in paraVal]
        parameter = paraVal[1]
        value = cleanValue(paraVal[2])
        d = parameters
        for g in groups[:-1]:
            d = d.setdefault(g, {})
        d[groups[-1]] = {parameter: value}


    # Get parameters read from the XML file of the example
    parameters.update(readXmlParameters(content, filePath))

    # Get lambda calculated and evaluate them with the values found above
    lambdas = {}
    for m in re.findall(reLambda, content):
        parameter = re.search(r'set\s*<\s*(?:\w+::)*(\w+)', m).group(1)
        lambdas[parameter] = m[m.find("{")+1:m.rfind("}")]
    # Parameters set with other arguments, such as expressions, booleans or enums,
    # are shown with their value as well
    expressions = readSetExpressions(content)
    others = [name for name in expressions if name not in parameters and name not in lambdas]
    parameters.update(evaluateLambdas(parameters, lambdas, expressions,
                                      readParameterTypes(filePath.parent), readInvCs2(filePath.parent), others))

    #pprint(parameters)
    # Flatten into rows, split into top-level and subgroups
    top_rows = []
    subgroup_rows = []
    for key, value in parameters.items():
        if isinstance(value, dict):
            subgroup_rows.extend(flatten(value, key))
        else:
            top_rows.append({"Parameter": key, "Value": value})

    top_rows.sort(key=lambda r: r["Parameter"])
    subgroup_rows.sort(key=lambda r: r["Parameter"])

    rows = top_rows + subgroup_rows


    # return early if no parameters are found
    if(not rows):
        return None

    # warn about parameters without an entry in parameterMap.py
    for row in rows:
        if parameterMap.lookup(row["Parameter"], example) is None:
            print(f"Warning: {row['Parameter']} has no entry in parameterMap.py", file=sys.stderr)

    #pprint(rows)
    return renderTable(rows, attributeLattices(content), example)

'''
Renders the rows as a markdown table, with the symbols, units and descriptions
of parameterMap.py for the example. For coupled problems, latticeOf maps
parameters to the lattices they are specific to, shown in a Lattice column
'''
def renderTable(rows, latticeOf={}, example=""):
    withLattice = any(row["Parameter"] in latticeOf for row in rows)
    table = ""
    header = "|Parameter|" + ("Lattice|" if withLattice else "") + "Symbol|Value|Unit|Description|\n"
    seperator = "|-----" * header.count("|", 1) + "|\n"
    table += header
    table += seperator
    for row in rows:
        param = parameterMap.lookup(row["Parameter"], example)
        symbol = parameterMap.formatSymbol(param)
        unit = parameterMap.formatUnit(param)
        description = param.description if param else ""
        lattice = f"{latticeOf.get(row["Parameter"], "")}|" if withLattice else ""
        value = str(row["Value"]).replace("|", r"\|")
        r = f"|{row["Parameter"]}|{lattice}{symbol}|{value}|{unit}|{description}|\n"
        table += r
    return table
    


'''
Writes generated table into the doc directory of the example, or to outPath
if given, e.g. for a page that documents the programs of several directories
'''
def writeToFile(table, origFilePath: Path, outPath: Path = None):
    if outPath is None:
        # leading underscore keeps quarto from rendering the table as a page
        outPath = origFilePath.parent/"doc"/"_ParameterTable.qmd"
    outPath.parent.mkdir(parents=True, exist_ok=True)
    with open(outPath, "w", encoding="utf-8") as f:
        f.write(table + "\n")
    print(f"Wrote table to {outPath}")

'''
Returns the source of the example: the headers it includes from the examples
directory (e.g. case.h, where some examples set their parameters), followed
by the file itself, so that its set calls take precedence
'''
def readSources(cppPath: Path, seen=None):
    seen = set() if seen is None else seen
    seen.add(cppPath)
    content = cppPath.read_text(encoding="utf-8")
    examplesDir = Path(__file__).resolve().parents[2]/"examples"
    headers = ""
    for include in re.findall(r'^\s*#\s*include\s+"([^"]+)"', content, flags=re.M):
        header = (cppPath.parent/include).resolve()
        if header.is_file() and examplesDir in header.parents and header not in seen:
            headers += readSources(header, seen) + "\n"
    return renameSetupParameters(headers + content)

'''
Some examples set their parameters in a function such as
setDefaultParameters(MyCase::ParametersD& params). Its set calls are renamed
to myCaseParameters.set, so that they are found like those in main(). Other
functions are left alone, since they write results during the simulation.
'''
def renameSetupParameters(content):
    reSetup = r'\bset\w*Parameters\s*\(\s*(?:\w+::)*ParametersD\s*&\s*(\w+)\s*\)\s*\{'
    for m in reversed(list(re.finditer(reSetup, content))):
        depth, i = 1, m.end()
        while i < len(content) and depth > 0:
            depth += {"{": 1, "}": -1}.get(content[i], 0)
            i += 1
        body = re.sub(r'\b' + m.group(1) + r'\s*\.\s*(?:template\s+)?set\s*<', 'myCaseParameters.set<', content[m.end():i])
        content = content[:m.end()] + body + content[i:]
    return content

'''
Removes comments and line breaks from a value, e.g. of a matrix written over
several lines, so that it fits into a table cell
'''
def cleanValue(value):
    value = re.sub(r'//[^\n]*|/\*[\s\S]*?\*/', '', value)
    return " ".join(value.split()).strip(' "();')

'''
Splits the source into the signatures and bodies of its top-level functions;
namespaces, structs and classes are searched for functions as well
'''
def functionBodies(code):
    bodies, depth, start, headStart = [], 0, 0, 0
    for i, ch in enumerate(code):
        if ch == "{":
            if depth == 0:
                start = i
            depth += 1
        elif ch == "}" and depth > 0:
            depth -= 1
            if depth == 0:
                head, body = code[headStart:start], code[start+1:i]
                if re.search(r'\b(?:namespace|struct|class)\b', head) and "(" not in head:
                    bodies.extend(functionBodies(body))
                else:
                    bodies.append((head, body))
                headStart = i + 1
        elif ch == ";" and depth == 0:
            headStart = i + 1
    return bodies

'''
For coupled problems, returns the lattices each parameter is specific to, e.g.
{"POISSON_RELAXATION_TIME": "Poisson", "DIFFUSION": "Concentration"}.

A parameter belongs to all lattices whose objects the functions that read it
use, e.g. getLattice(Poisson{}), or getLattice(Concentration<ID>{}), which
stands for all instances Concentration<0>, Concentration<1>, ... A function
for several lattices, such as a coupling or the time loop, counts for all of
them, as does a function that uses no lattice, such as the mesh, the geometry
or main(), or that gets a lattice as an argument. So a parameter is only listed if it is specific to some of the
lattices. A family whose instances are all included is shown by its name.
'''
def attributeLattices(content):
    code = re.sub(r'//[^\n]*|/\*[\s\S]*?\*/|"(?:[^"\\]|\\.)*"',
                  lambda m: '""' if m.group(0).startswith('"') else '', content)
    case = re.search(r'using\s+MyCase\s*=\s*Case\s*<([\s\S]*?)>\s*;', code)
    if not case:
        return {}
    lattices = re.findall(r'(\w+(?:\s*<\s*\w+\s*>)?)\s*,\s*Lattice\s*<', case.group(1))
    lattices = list(dict.fromkeys(re.sub(r'\s+', '', l) for l in lattices))
    if len(lattices) < 2:
        return {}
    families = {}
    for lattice in lattices:
        families.setdefault(lattice.split("<")[0], []).append(lattice)

    specific = {}
    for head, body in functionBodies(code):
        referenced = set()
        for family, members in families.items():
            # lattice objects such as getLattice(NavierStokes{}) or names::NavierStokes{};
            # type arguments such as value_t_of<NavierStokes> name no lattice to work on
            for arg in re.findall(r'\b' + family + r'\b(?:\s*<\s*(\w+)\s*>)?\s*\{', body):
                instance = f"{family}<{arg}>"
                referenced |= {instance} if instance in members else set(members)
        if not referenced or re.search(r'\b(?:Super|Block)?Lattice\s*<[^;{]*>\s*&', head):
            # mesh, geometry and main apply to all lattices, and a lattice passed
            # as an argument may be any of them
            referenced = set(lattices)
        for parameter in re.findall(r'\.\s*(?:template\s+)?get\s*<\s*(?:\w+::)*(\w+)\s*>\s*\(\s*\)', body):
            specific.setdefault(parameter, set()).update(referenced)

    latticeOf = {}
    for parameter, owners in specific.items():
        if owners == set(lattices):
            continue
        names = []
        for family, members in families.items():
            if set(members) <= owners:
                names.append(family)
            else:
                names.extend(m for m in members if m in owners)
        latticeOf[parameter] = ", ".join(names)
    return latticeOf

'''
Resolves parameters set via config["A"]["B"].get<T>() with the values
of the XML file read by the XMLreader of the example
'''
def readXmlParameters(content, cppPath: Path):
    xmlFile = re.search(reXmlFile, content)
    xmlName = re.search(reXmlName, content)
    if not xmlFile or not xmlName:
        return {}
    xmlPath = cppPath.parent/xmlFile.group(1)
    if not xmlPath.exists():
        print(f"Warning: {xmlPath} not found", file=sys.stderr)
        return {}
    root = ET.parse(xmlPath).getroot()

    reXml = (r'myCaseParameters\.set<(\w+)\s*>\(\s*' + xmlName.group(1)
             + r'((?:\s*\["[^"]*"\])+)\s*\.get<[\w:]+\s*>\(\)\s*\)\s*;')
    parameters = {}
    for parameter, groups in re.findall(reXml, content):
        groups = re.findall(r'\["([^"]*)"\]', groups)
        node = root.find("/".join(groups))
        if node is None or node.text is None:
            print(f"Warning: {'/'.join(groups)} not found in {xmlPath}", file=sys.stderr)
            continue
        parameters[parameter] = node.text.strip()
    return parameters

'''
Reads the value types of the parameters from their declarations in
src/case/parameters.h and in the files of the example, which take
precedence. Returns "int", "double", "vector:<size>", or the declared type
name. The size of FIELD_BASE<C,U,Q> is C + U*d + Q*q; it is only known for
Q = 0 and, for U > 0, if the example has lattices of a single dimension d.
'''
def readParameterTypes(exampleDir: Path):
    files = [libraryParameters] + sorted(exampleDir.glob("*.h")) + sorted(exampleDir.glob("*.cpp"))
    dimensions = set()
    for f in files[1:]:
        dimensions |= {int(d) for d in re.findall(r'\bD(\d)Q\d+\b', f.read_text(encoding="utf-8", errors="ignore"))}
    types = {}
    for f in files:
        if not f.exists():
            continue
        for name, typed, scalar, sizes in re.findall(reStruct, f.read_text(encoding="utf-8", errors="ignore")):
            t = typed or scalar or "double"
            sizes = [x.strip() for x in sizes.split(",")] if sizes else []
            if all(x.isdigit() for x in sizes) and sizes[2:3] in ([], ["0"]):
                c, u = int(sizes[0]) if sizes else 1, int(sizes[1]) if len(sizes) > 1 else 0
                if u and len(dimensions) == 1:
                    t = f"vector:{c + u * next(iter(dimensions))}"
                elif not u and c > 1:
                    t = f"vector:{c}"
            types[name] = "int" if re.search(r'int|size_t|unsigned|long', t) else t
    return types

'''
Returns the arguments of all set<NAME>(...) calls that are not lambdas, such as
set<parameters::TEMPERATURE>(300.) or set<X>((T)1.e-5), which the lambdas may
read. A later call overrides an earlier one.
'''
def readSetExpressions(content):
    expressions = {}
    for m in re.finditer(reSetCall, content):
        depth, i = 1, m.end()
        while i < len(content) and depth > 0:
            depth += {"(": 1, ")": -1}.get(content[i], 0)
            i += 1
        argument = content[m.end():i-1].strip()
        if not argument.startswith("["):
            expressions[m.group(1)] = argument
    return expressions

'''
Returns 1/c_s^2 of the DdQq lattices declared by the example, as defined by
cs2<D,Q> in src/descriptor/definition/common.h. Returns None if the example
declares no known lattice or lattices with different c_s^2 (e.g. D3Q19 and
D3Q7), since a lambda does not tell for which lattice it is evaluated.
'''
def readInvCs2(exampleDir: Path):
    cs2 = {}
    if libraryLattices.exists():
        reCs2 = r'cs2\s*<\s*(\d+)\s*,\s*(\d+)\s*>\s*=\s*\{\s*(\d+)\s*,\s*(\d+)\s*\}'
        for d, q, num, den in re.findall(reCs2, libraryLattices.read_text(encoding="utf-8")):
            cs2[(int(d), int(q))] = int(den) / int(num)
    found = set()
    for f in sorted(exampleDir.glob("*.h")) + sorted(exampleDir.glob("*.cpp")):
        for d, q in re.findall(r'\bD(\d)Q(\d+)\b', f.read_text(encoding="utf-8", errors="ignore")):
            found.add(cs2.get((int(d), int(q))))
    return found.pop() if len(found) == 1 else None

'''
Vector of the parameter set with the element-wise arithmetic of olb::Vector
'''
class Vec(list):
    def _apply(self, other, f):
        if isinstance(other, list):
            return Vec(f(a, b) for a, b in zip(self, other))
        return Vec(f(a, other) for a in self)
    def __add__(self, other):  return self._apply(other, lambda a, b: a + b)
    def __sub__(self, other):  return self._apply(other, lambda a, b: a - b)
    def __rsub__(self, other): return self._apply(other, lambda a, b: b - a)
    def __mul__(self, other):  return self._apply(other, lambda a, b: a * b)
    def __neg__(self):         return Vec(-a for a in self)
    __radd__ = __iadd__ = __add__
    __rmul__ = __imul__ = __mul__
    __isub__ = __sub__

'''
Division and remainder with the semantics of C++: both truncate towards zero
for two integers
'''
def cDiv(a, b):
    if isinstance(a, list) or isinstance(b, list):
        return Vec(cDiv(x, y) for x, y in zip(a if isinstance(a, list) else [a]*len(b),
                                              b if isinstance(b, list) else [b]*len(a)))
    if isinstance(a, int) and isinstance(b, int):
        return int(a / b)
    return a / b

def cMod(a, b):
    if isinstance(a, int) and isinstance(b, int):
        return int(math.fmod(a, b))
    return math.fmod(a, b)

# helpers of src/utilities/physHelpers.h
def molecularMass(molarMass):
    return molarMass / physConstants["avogadroNumber"]

def idealGasDensity(molarMass, pressure, temperature):
    return molecularMass(molarMass) * pressure / physConstants["boltzmannConstant"] / temperature

def gasDynamicViscosity(molarMass, pressure, temperature, kineticDiameter):
    sigma = math.pi * kineticDiameter * kineticDiameter
    return (2. / 3. / math.sqrt(math.pi) * math.sqrt(molarMass * physConstants["universalGasConst"] * temperature)
            / sigma / physConstants["avogadroNumber"])

def meanFreePath(molarMass, pressure, temperature, viscosity):
    return viscosity / pressure * math.sqrt(math.pi * physConstants["boltzmannConstant"] * temperature / 2. / molecularMass(molarMass))

def debyeLength(dielectricC, valence, temperature, concentration):
    e = physConstants["elementaryCharge"]
    return math.sqrt(dielectricC * physConstants["boltzmannConstant"] * temperature / 2 / e / e
                     / valence / valence / concentration / physConstants["avogadroNumber"])

# functions available to the lambdas as util::NAME or std::NAME
lambdaFunctions = {
    "pow": math.pow, "sqrt": math.sqrt, "exp": math.exp, "log": math.log, "log10": math.log10,
    "abs": abs, "fabs": abs, "sin": math.sin, "cos": math.cos, "tan": math.tan,
    "atan": math.atan, "atan2": math.atan2, "floor": math.floor, "ceil": math.ceil,
    "min": min, "max": max,
    "molecularMass": molecularMass, "idealGasDensity": idealGasDensity,
    "gasDynamicViscosity": gasDynamicViscosity, "meanFreePath": meanFreePath,
    "debyeLength": debyeLength,
}

'''
Translates the body of a lambda from C++ into Python statements that store
the returned value in _result
'''
def translateLambda(body):
    e = re.sub(r'//[^\n]*|/\*[\s\S]*?\*/', '', body)
    e = re.sub(r'\b\w+\s*\.\s*(?:template\s+)?get\s*<\s*(?:\w+::)*(\w+)\s*>\s*\(\s*\)', r'_get("\1")', e)
    e = re.sub(r'static_cast\s*<\s*(?:int|std::size_t|size_t)\s*>\s*\(|\b(?:int|std::size_t|size_t)\s*[({]', '_int(', e)
    e = re.sub(r'\btrue\b', 'True', re.sub(r'\bfalse\b', 'False', e))
    e = re.sub(r'physConstants::(\w+)\s*(?:<[^<>]*>)?\s*\(\s*\)', lambda m: repr(physConstants[m.group(1)]), e)
    e = re.sub(r'descriptors::invCs2\s*<[^<>]*>\s*\(\s*\)', '_invCs2()', e)
    e = re.sub(r'std::numbers::pi(?:_v\s*<[^<>]*>)?|\bM_PI\b', '_pi', e)
    e = re.sub(r'\b(?:util|std)::(\w+)\s*(?:<[^<>]*>)?\s*\(', r'\1(', e)
    e = re.sub(r'static_cast\s*<\s*(?:T|double|float)\s*>\s*\(|\b(?:T|double|float)\s*\(', '_float(', e)
    # a C-style cast binds like a unary operator; CSemantics turns ~ into _float
    e = re.sub(r'\(\s*(?:T|double|float)\s*\)', '~', e)
    e = re.sub(r'\bVector\s*(?:<[^<>]*>)?\s*[({]', '_vec(', e)
    e = e.replace("{", "_vec(").replace("}", ")")
    e = re.sub(r'(\d\.?\d*(?:[eE][-+]?\d+)?)[fFuUlL]+\b', r'\1', e)

    lines = []
    for statement in e.split(";"):
        statement = " ".join(statement.split())
        if not statement:
            continue
        ret = re.fullmatch(r'return\s+(.+)', statement)
        decl = re.fullmatch(r'(?:const\s+)?(auto|int|std::size_t|size_t|T|double|float|Vector\s*(?:<[^<>]*>)?)\s*&?\s+(\w+)\s*=\s*(.+)', statement)
        if ret:
            lines.append(f"_result = {ret.group(1)}")
        elif decl and decl.group(1) in ("int", "std::size_t", "size_t"):
            lines.append(f"{decl.group(2)} = _int({decl.group(3)})")
        elif decl:
            lines.append(f"{decl.group(2)} = {decl.group(3)}")
        else:
            lines.append(statement)
    return "\n".join(lines)

'''
Replaces / and % by their C++ counterparts and compound assignments by
plain ones
'''
class CSemantics(ast.NodeTransformer):
    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, (ast.Div, ast.Mod)):
            fn = "_div" if isinstance(node.op, ast.Div) else "_mod"
            return ast.Call(ast.Name(fn, ast.Load()), [node.left, node.right], [])
        return node

    def visit_UnaryOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Invert):
            return ast.Call(ast.Name("_float", ast.Load()), [node.operand], [])
        return node

    def visit_AugAssign(self, node):
        load = ast.parse(ast.unparse(node.target), mode="eval").body
        return ast.Assign([node.target], self.visit(ast.BinOp(load, node.op, node.value)))

allowedNodes = (ast.Module, ast.Assign, ast.Expr, ast.Name, ast.Load, ast.Store, ast.Constant,
                ast.BinOp, ast.UnaryOp, ast.Call, ast.Subscript, ast.operator, ast.unaryop)

'''
Evaluates the body of a lambda; get(NAME) returns the value of p.get<NAME>()
'''
def evaluateLambda(body, get, invCs2=None):
    tree = ast.fix_missing_locations(CSemantics().visit(ast.parse(translateLambda(body))))
    for node in ast.walk(tree):
        if not isinstance(node, allowedNodes) or (isinstance(node, ast.Call) and not isinstance(node.func, ast.Name)):
            raise ValueError(f"unsupported expression ({type(node).__name__})")
    def invCs2OfLattice():
        if invCs2 is None:
            raise ValueError("invCs2 needs a single lattice, the example declares none or several")
        return invCs2
    env = {"__builtins__": {}, "_get": get, "_invCs2": invCs2OfLattice, "_div": cDiv, "_mod": cMod, "_int": int, "_float": float,
           "_vec": lambda *a: Vec(a), "_pi": math.pi, **lambdaFunctions}
    exec(compile(tree, "<lambda>", "exec"), env)
    if "_result" not in env:
        raise ValueError("no return statement")
    return env["_result"]

def convertValue(value, type):
    if type.startswith("vector:"):
        # a scalar set into a vector is assigned to all its components, as in C++
        if not isinstance(value, list):
            value = [value] * int(type.split(":")[1])
        type = "double"
    if isinstance(value, list):
        return Vec(convertValue(v, type) for v in value)
    if type == "int":
        return int(value)
    if type == "double":
        return float(value)
    return value

def formatValue(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, list):
        return "{" + ", ".join(formatValue(v) for v in value) + "}"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)

'''
Evaluates the lambdas like ParametersD does: on demand, with the final values
of the parameters they read. The values come from the arguments of the set
calls, overridden by the values of the table (e.g. those read from XML), and
by the lambdas. Returns the values to show in the table; a lambda that
cannot be evaluated is shown as λ. The parameters in others
are set with an expression, which is shown as written if it cannot be
evaluated, e.g. an enum such as RayMode::FastRayZ.
'''
def evaluateLambdas(parameters, lambdas, expressions, types, invCs2=None, others=()):
    bodies = {name: f"return {expression}" for name, expression in expressions.items()}
    bodies.update({name: f"return {raw}" for name, raw in parameters.items() if isinstance(raw, str)})
    bodies.update(lambdas)

    results = {}
    evaluating = set()
    def get(name):
        if name not in bodies:
            raise ValueError(f"{name} is not set")
        if name not in results:
            if name in evaluating:
                raise ValueError(f"{name} depends on itself")
            evaluating.add(name)
            try:
                results[name] = convertValue(evaluateLambda(bodies[name], get, invCs2), types.get(name, "double"))
            except Exception as err:
                raise ValueError(f"{name} -> {err}") from None
            finally:
                evaluating.discard(name)
        value = results[name]
        return Vec(value) if isinstance(value, list) else value

    shown = {}
    for name in lambdas:
        try:
            shown[name] = formatValue(get(name))
        except Exception as err:
            print(f"Warning: could not evaluate {err}", file=sys.stderr)
            shown[name] = "λ"
    for name in others:
        try:
            shown[name] = formatValue(get(name))
        except Exception:
            shown[name] = cleanValue(expressions[name])
    return shown

'''
Flattens the nested dict
'''
def flatten(data, prefix=""):
    rows = []
    for key, value in data.items():
        full_key = f"{prefix}.{key}" if prefix else key
        if isinstance(value, dict):
            rows.extend(flatten(value, full_key))
        else:
            rows.append({"Parameter": full_key, "Value": value})
    return rows


if __name__ == "__main__":
    main()



