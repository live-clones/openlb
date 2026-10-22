#!/usr/bin/env nix-shell
#! nix-shell -i python3 -p python3

import sys
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from pprint import pprint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parameterMap

reSimple   = r'myCaseParameters\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reSubgroup = r'myCaseParameters\["[^"]*"\]\s*\["[^"]*"\]\s*\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reLambda   = r'myCaseParameters\.set<\w+\s*>\(\[\]\s*\([^)]*\)\s*\{[\s\S]*?\}\s*\)\s*;'
reXmlFile  = r'"([^"]+\.xml)"'
reXmlName  = r'XMLreader\s+(\w+)'


def main():
    filePath = Path(sys.argv[1]).resolve()
    with open(filePath, 'r', encoding='utf-8') as f:
        content = f.read()

    # Get all simple parameters and their values
    simpleMatch = re.findall(reSimple, content)
    parameters = {}
    for m in simpleMatch:
        #print(m)
        m = m.replace("<","!").replace(">","!").split("!")
        m = [x.strip() for x in m]
        parameter = m[1]
        value = m[2].strip(" \"();")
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
        value = paraVal[2].strip(' "();')
        d = parameters
        for g in groups[:-1]:
            d = d.setdefault(g, {})
        d[groups[-1]] = {parameter: value}


    # Get parameters read from the XML file of the example
    parameters.update(readXmlParameters(content, filePath))

    # Get lambda calculated
    lambdaMatch = re.findall(reLambda, content)
    for m in lambdaMatch:
        m = m.replace("<",",").replace(">",",").split(",")
        m = [x.strip() for x in m]
        parameter = m[1]
        parameters[parameter] = "λ"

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


    # exit early if no parameters are found
    if(not rows):
        print("No parameters found in:", filePath)
        exit()

    # warn about parameters without an entry in parameterMap.py
    for row in rows:
        if parameterMap.lookup(row["Parameter"]) is None:
            print(f"Warning: {row['Parameter']} has no entry in parameterMap.py", file=sys.stderr)

    #pprint(rows)
    table = renderTable(rows)
    print(table)
    writeToFile(table, filePath)
    
def renderTable(rows):
    table = ""
    header = "|Parameter|Symbol|Value|Unit|Description|\n"
    seperator = "|-----|-----|-----|-----|-----|\n"
    table += header
    table += seperator
    for row in rows:
        param = parameterMap.lookup(row["Parameter"])
        symbol = parameterMap.formatSymbol(param)
        unit = parameterMap.formatUnit(param)
        description = param.description if param else ""
        r = f"|{row["Parameter"]}|{symbol}|{row["Value"]}|{unit}|{description}|\n"
        table += r
    return table
    


'''
Writes generated table into the doc directory of the example
'''
def writeToFile(table, origFilePath: Path):
    parent = origFilePath.parent
    # leading underscore keeps quarto from rendering the table as a page
    filename = "_ParameterTable.qmd"
    docDir = parent/"doc"
    docDir.mkdir(parents=True, exist_ok=True)
    outPath = docDir/filename
    with open(outPath, "w", encoding="utf-8") as f:
        f.write(table + "\n")
    print(f"Wrote table to {outPath}")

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



