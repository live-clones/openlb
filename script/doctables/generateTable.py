#!/usr/bin/env nix-shell
#! nix-shell -p python3
#! nix-shell -i python3

import sys
import re
from pathlib import Path
from pprint import pprint

reSimple   = r'myCaseParameters\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reSubgroup = r'myCaseParameters\["[^"]*"\]\s*\["[^"]*"\]\s*\.set<\w+\s*>\(\s*(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?|"(?:[^"\\]|\\.)*"|\{[\s\S]*?\})\s*\)\s*;'
reLambda   = r'myCaseParameters\.set<\w+\s*>\(\[\]\s*\([^)]*\)\s*\{[\s\S]*?\}\s*\)\s*;'


def main():
    filePath = Path(sys.argv[1]).resolve()
    with open(filePath, 'r', encoding='utf-8') as f:
        content = f.read()

    # Get all simple parameters and their values
    simpleMatch = re.findall(reSimple, content)
    parameters = {}
    for m in simpleMatch:
        #print(m)
        m = m.replace("<",",").replace(">",",").split(",")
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


    # Get lambda calculated
    lambdaMatch = re.findall(reLambda, content)
    for m in lambdaMatch:
        m = m.replace("<",",").replace(">",",").split(",")
        m = [x.strip() for x in m]
        parameter = m[1]
        parameters[parameter] = "λ"

    pprint(parameters)

if __name__ == "__main__":
    main()



