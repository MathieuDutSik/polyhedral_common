# The CI drivers are fed to GAP on stdin. On an error GAP enters the break
# loop and then consumes the remaining lines of the driver as break loop
# input, so execution still reaches CI_Write_Ok, the CI_CONCLUSION file gets
# written and the CI job passes although the test never ran. Terminate on any
# error instead. This is armed here so that every driver reading common.g gets
# it, before any of its own code runs.
OnBreak:=function()
    Print("A GAP error occurred, aborting the test\n");
    ForceQuitGap(1);
end;

starts_with:=function(big_str, small_str)
    local len_sma, len_big, red_str;
    len_sma:=Length(small_str);
    len_big:=Length(big_str);
    if len_sma > len_big then
        return fail;
    fi;
    red_str:=big_str{[1..len_sma]};
    if red_str<>small_str then
        return fail;
    fi;
    return big_str{[len_sma+1..len_big]};
end;

GetFreeFile:=function(prefix)
    local iFile, eFile;
    iFile:=1;
    while(true)
    do
        eFile:=Concatenation(prefix, String(iFile));
        if IsExistingFile(eFile)=false then
            return eFile;
        fi;
        iFile:=iFile + 1;
    od;
end;

ReadTextFile:=function(FileIn)
    local ListLines, file, TheRead, len, TheReadRed;
    ListLines:=[];
    if IsExistingFile(FileIn)=false then
        Print("ReadTextFile error, the file FileIn=", FileIn, " is missing\n");
        Error("Correct your stuff");
    fi;
    file:=InputTextFile(FileIn);
    while(true)
    do
        TheRead:=ReadLine(file);
        if TheRead=fail then
            break;
        fi;
        len:=Length(TheRead);
        TheReadRed:=TheRead{[1..len-1]};
        Add(ListLines, TheReadRed);
    od;
    CloseStream(file);
    return ListLines;
end;

# The root of the polyhedral_common source code, determined from the
# current directory: the CI tests all run from CI_tests/<section>, so
# the root is two levels up. This replaces the former
# POLYHEDRAL_COMMON_SOURCE_CODE environment variable, which could
# silently point at another checkout with stale binaries.
GetSourceCodePath:=function()
    local path, TmpDir, TmpFile, list_lines;
    path:="../..";
    if IsExistingFile("../common.g")=false or IsDirectoryPath(Concatenation(path, "/src_poly"))=false then
        Print("The current directory does not look like a CI_tests section\n");
        Print("of the polyhedral_common source code\n");
        Error("Run the test from its directory CI_tests/<section>");
    fi;
    # The absolute path is needed, since some drivers run the binaries
    # from a subdirectory of the test section.
    TmpDir:=DirectoryTemporary();
    TmpFile:=Filename(TmpDir, "cwd");
    Exec(Concatenation("(cd ", path, " && pwd > ", TmpFile, ")"));
    list_lines:=ReadTextFile(TmpFile);
    if Length(list_lines)>=1 then
        return list_lines[1];
    fi;
    Error("Failed to determine the absolute source code path");
end;

# The paths found by GetBinaryFilename, by program name. The search runs
# find over the whole source tree, which costs from tens of milliseconds
# on a fresh checkout to a third of a second on a large working tree,
# and a test calls the same programs many times. A program rebuilt
# during a GAP session is therefore not seen before the next session.
GetBinaryFilename_Cache:=rec();

# The path of the program FileName, or fail when it is neither built in the
# tree nor in the PATH.
FindBinaryFilename:=function(FileName)
    local TmpDir, read_first_line, path, TmpFileB, command, eProg, FullProg, TmpFile;
    if IsBound(GetBinaryFilename_Cache.(FileName)) then
        return GetBinaryFilename_Cache.(FileName);
    fi;
    TmpDir:=DirectoryTemporary();
    read_first_line:=function(TheFile)
        local list_lines;
        list_lines:=ReadTextFile(TheFile);
        if Length(list_lines)>=1 then
            return list_lines[1];
        fi;
        return fail;
    end;
    # Search the source code tree of the current directory. Several
    # builds of the binary can be present (e.g. src_poly and build/bin);
    # the most recently built one is used.
    path:=GetSourceCodePath();
    TmpFileB:=Filename(TmpDir, "TestB.in");
    command:=Concatenation("(cd ", path, " && find . -name ", FileName, " -type f -exec ls -t {} + > ", TmpFileB, ")");
    Exec(command);
    eProg:=read_first_line(TmpFileB);
    if eProg<>fail then
        FullProg:=Concatenation(path, "/", eProg);
        if IsExistingFile(FullProg)=false then
            Print("FullProg=", FullProg, "\n");
            Error("The file should exist A");
        fi;
        GetBinaryFilename_Cache.(FileName):=FullProg;
        return FullProg;
    fi;
    # Fall back to the PATH for binaries not built in the tree.
    TmpFile:=Filename(TmpDir, "Test.in");
    Exec("which ", FileName, " > ", TmpFile);
    eProg:=read_first_line(TmpFile);
    if eProg<>fail then
        if IsExistingFile(eProg)=false then
            Print("eProg=", eProg, "\n");
            Error("The file should exist B");
        fi;
        GetBinaryFilename_Cache.(FileName):=eProg;
        return eProg;
    fi;
    return fail;
end;

GetBinaryFilename:=function(FileName)
    local eProg;
    eProg:=FindBinaryFilename(FileName);
    if eProg = fail then
        Print("We failed to find the program ", FileName, "\n");
        Print("We did not find it in the source code tree nor in the PATH\n");
        Error("Please make it available by compiling it");
    fi;
    return eProg;
end;


# The tiers of the cases: a case of the family FAMILY, named by its
# field name, has its time under the SANITY_CHECK build in tiers/FAMILY.txt
# of the directory of the test (MakeTiers.py), the lines
# "name<TAB>tier<TAB>sel<TAB>seconds", tier 10sec, 30sec, 5min or long, sel
# "a" for the selection of the tier. The environment variable CI_TIER, a
# comma separated list ("10sec_a", "10sec", ..., "all", the default)
# chooses the cases; CI_QUICK=1 without CI_TIER is CI_TIER=10sec. A case
# without a time (a new one) is always taken, and reported. The cases of
# the file named by CI_EXCLUDE (CI_ExcludedNames) are left out. A case
# beyond the bound of its tier is reported by a line CI_BEYOND_TIER.
#
# In a test:
#   ListCase:=CI_TierCases("FAMILY", ReadAsFunction("cases.g")());
#   for eCase in ListCase do
#       CI_CaseStart("FAMILY", eCase.name);
#       ...
#   od;
#   CI_CaseEnd();
# which prints "CI_CASE_TIME FAMILY seconds name" for every case.
#
# The lines read by MakeTiers.py are printed whole (CI_PrintLine), without
# the line breaks of Print at the width of the screen.
CI_PrintLine:=function(arg)
    local status;
    status:=PrintFormattingStatus("*stdout*");
    SetPrintFormattingStatus("*stdout*", false);
    CallFuncList(Print, arg);
    SetPrintFormattingStatus("*stdout*", status);
end;

# The data lines of a file of the cases: its nonempty lines that are not a
# comment (starting with #).
CI_DataLines:=function(FileName)
    return Filtered(SplitString(StringFile(FileName), "\n"),
                    x -> Length(x) > 0 and x[1] <> '#');
end;

CI_TierWanted:=function()
    local env;
    env:=GAPInfo.SystemEnvironment;
    if IsBound(env.CI_TIER) and env.CI_TIER <> "" then
        return SplitString(env.CI_TIER, ",");
    fi;
    if IsBound(env.CI_QUICK) and env.CI_QUICK = "1" then
        return ["10sec"];
    fi;
    return ["all"];
end;

CI_TierTable:=function(family)
    local FileName, table, line, w;
    FileName:=Concatenation("tiers/", family, ".txt");
    table:=rec(names:=[], entries:=[]);
    if not IsExistingFile(FileName) then
        return table;
    fi;
    for line in SplitString(StringFile(FileName), "\n") do
        if Length(line) > 0 and line[1] <> '#' then
            w:=SplitString(line, "\t");
            Add(table.names, w[1]);
            Add(table.entries, [w[2], w[3]]);
        fi;
    od;
    return table;
end;

# The cases excluded by the file of the environment variable CI_EXCLUDE,
# the lines "FAMILY<TAB>name": the list of these names for the family. A
# file that cannot be read is an error, since it would run the cases it
# leaves out.
CI_ExcludedNames:=function(family)
    local env, line, w, ListName;
    env:=GAPInfo.SystemEnvironment;
    ListName:=[];
    if not IsBound(env.CI_EXCLUDE) or env.CI_EXCLUDE = "" then
        return ListName;
    fi;
    if not IsExistingFile(env.CI_EXCLUDE) then
        Error("CI_ExcludedNames: cannot read CI_EXCLUDE=", env.CI_EXCLUDE);
    fi;
    for line in SplitString(StringFile(env.CI_EXCLUDE), "\n") do
        if Length(line) > 0 and line[1] <> '#' then
            w:=SplitString(line, "\t");
            if Length(w) = 2 and w[1] = family then
                Add(ListName, w[2]);
            fi;
        fi;
    od;
    return ListName;
end;

# The bound in seconds of a tier, fail for "long".
CI_TierBound:=function(tier)
    if tier = "10sec" then
        return 10;
    elif tier = "30sec" then
        return 30;
    elif tier = "5min" then
        return 300;
    fi;
    return fail;
end;

# The bounds of the tiers of the cases chosen, by family and name, for the
# report of a case beyond its tier in CI_CaseEnd.
CI_CaseBounds:=rec();

CI_TierCases:=function(family, ListCase)
    local wanted, table, excluded, ListRet, eCase, pos, tier, sel, n_untimed, n_excluded;
    wanted:=CI_TierWanted();
    table:=CI_TierTable(family);
    excluded:=CI_ExcludedNames(family);
    CI_CaseBounds.(family):=rec();
    ListRet:=[];
    n_untimed:=0;
    n_excluded:=0;
    for eCase in ListCase do
        pos:=Position(table.names, eCase.name);
        if eCase.name in excluded then
            CI_PrintLine("CI_EXCLUDED ", family, " ", eCase.name, "\n");
            n_excluded:=n_excluded + 1;
        elif pos = fail then
            if wanted <> ["all"] then
                CI_PrintLine("CI_UNTIMED ", family, " ", eCase.name, "\n");
            fi;
            n_untimed:=n_untimed + 1;
            Add(ListRet, eCase);
        else
            tier:=table.entries[pos][1];
            sel:=table.entries[pos][2];
            if "all" in wanted or tier in wanted
               or (sel = "a" and Concatenation(tier, "_a") in wanted) then
                Add(ListRet, eCase);
                CI_CaseBounds.(family).(eCase.name):=CI_TierBound(tier);
            fi;
        fi;
    od;
    CI_PrintLine("CI_TIER ", JoinStringsWithSeparator(wanted, ","), ": ", Length(ListRet),
          " cases of ", family, " run (", n_untimed, " untimed), ",
          Length(ListCase) - Length(ListRet), " skipped (", n_excluded, " excluded)\n");
    return ListRet;
end;

CI_CaseCurrent:=rec();

# A case beyond the bound of its tier is reported (the times vary with the
# machine), to be timed again (MakeTiers.py).
CI_CaseEnd:=function()
    local sec, family, name, bound;
    if IsBound(CI_CaseCurrent.name) then
        sec:=(NanosecondsSinceEpoch() - CI_CaseCurrent.start) / 10^8;
        family:=CI_CaseCurrent.family;
        name:=CI_CaseCurrent.name;
        CI_PrintLine("CI_CASE_TIME ", family, " ",
              Int(sec / 10), ".", Int(sec) mod 10, " ", name, "\n");
        if IsBound(CI_CaseBounds.(family)) and IsBound(CI_CaseBounds.(family).(name)) then
            bound:=CI_CaseBounds.(family).(name);
            if bound <> fail and sec > 10 * bound then
                CI_PrintLine("CI_BEYOND_TIER ", family, " ", Int(sec / 10), ".",
                      Int(sec) mod 10, " > ", bound, " ", name, "\n");
            fi;
        fi;
        Unbind(CI_CaseCurrent.name);
    fi;
end;

CI_CaseStart:=function(family, name)
    CI_CaseEnd();
    CI_CaseCurrent.family:=family;
    CI_CaseCurrent.name:=name;
    CI_CaseCurrent.start:=NanosecondsSinceEpoch();
end;

CI_Decision_Reset:=function()
    local FileName;
    FileName:="CI_CONCLUSION";
    if IsExistingFile(FileName) then
        RemoveFile(FileName);
    fi;
end;

CI_Write_Ok:=function()
    local FileName, TheCommand;
    FileName:="CI_CONCLUSION";
    TheCommand:=Concatenation("touch ", FileName);
    Exec(TheCommand);
end;

CI_PrintExistConclusion:=function()
    local FileName, test;
    FileName:="CI_CONCLUSION";
    test:=IsExistingFile(FileName);
    Print("CI_PrintExistConclusion, FileName=", FileName, " IsExist=", test, "\n");
end;

WriteStringFile:=function(eFile, strOut)
    local output;
    output:=OutputTextFile(eFile, true);
    SetPrintFormattingStatus(output, false);
    WriteAll(output, strOut);
    CloseStream(output);
end;


WriteMatrix:=function(output, EXT)
    local eEXT, eVal;
    AppendTo(output, Length(EXT), " ", Length(EXT[1]), "\n");
    for eEXT in EXT
    do
        for eVal in eEXT
        do
            AppendTo(output, " ", eVal);
        od;
        AppendTo(output, "\n");
    od;
end;

WriteMatrixFile:=function(eFile, EXT)
    local output, eEXT, eVal;
    output:=OutputTextFile(eFile, true);
    SetPrintFormattingStatus(output, false);
    WriteMatrix(output, EXT);
    CloseStream(output);
end;

STRING_Split:=function(eStr, ePat)
  local lenStr, lenPat, lenTest, ListMatch, i, eStrPart, ListStrInter, iVal, eVal, FirstVal, nbMatch, eStrInter;
  lenStr:=Length(eStr);
  lenPat:=Length(ePat);
  ListMatch:=[];
  lenTest:=lenStr - (lenPat-1);
  for i in [1..lenTest]
  do
    eStrPart:=eStr{[i..i+lenPat-1]};
    if eStrPart=ePat then
      Add(ListMatch, i);
    fi;
  od;
  nbMatch:=Length(ListMatch);
  if nbMatch=0 then
    return rec(ListStrInter:=[eStr], ListMatch:=[]);
  fi;
  Print("nbMatch=", nbMatch, "\n");
  ListStrInter:=[];
  for iVal in [1..nbMatch]
  do
    eVal:=ListMatch[iVal];
    if eVal>1 then
      if iVal>1 then
        FirstVal:=ListMatch[iVal-1]+lenPat;
      else
        FirstVal:=1;
      fi;
      eStrInter:=eStr{[FirstVal..eVal-1]};
      Add(ListStrInter, eStrInter);
    fi;
    if iVal=nbMatch then
      if eVal+lenPat<lenStr then
        FirstVal:=eVal+lenPat;
        eStrInter:=eStr{[FirstVal..lenStr]};
        Add(ListStrInter, eStrInter);
      fi;
    fi;
  od;
  return rec(ListStrInter:=ListStrInter, ListMatch:=ListMatch);
end;

ReadLineRed:=function(file)
    local line, n_char, lineRed;
    line:=ReadLine(file);
    n_char:=Length(line) - 1;
    lineRed:=line{[1..n_char]};
    return lineRed;
end;



InputStreamMatrix:=function(is)
    local line, LStr, nbRow, nbCol, TheMat, iRow, eLine, eStr, val;
    line:=ReadLineRed(is);
    LStr:=SplitString(line, " ");
    nbRow:=Int(LStr[1]);
    nbCol:=Int(LStr[2]);
    TheMat:=[];
    for iRow in [1..nbRow]
    do
        line:=ReadLineRed(is);
        LStr:=SplitString(line, " ");
        eLine:=[];
        for eStr in LStr
        do
            if Length(eStr) > 0 then
                val:=Rat(eStr);
                Add(eLine, val);
            fi;
        od;
        if Length(eLine)<>nbCol then
            Print("iRow=", iRow, " line=", line, "\n");
            Print("LStr=", LStr, "\n");
            Print("|eLine|=", Length(eLine), " nbCol=", nbCol, "\n");
            Error("Inconsistent length of vector");
        fi;
        Add(TheMat, eLine);
    od;
    return TheMat;
end;

OutputStreamMatrix:=function(os, m)
    local n_row, n_col, i_row, i_col;
    n_row:=Length(m);
    n_col:=Length(m[1]);
    AppendTo(os, n_row, " ", n_col, "\n");
    for i_row in [1..n_row]
    do
        for i_col in [1..n_col]
        do
            AppendTo(os, " ", m[i_row][i_col]);
        od;
        AppendTo(os, "\n");
    od;
end;

# The vector format of ReadVectorFile on the C++ side: the number of
# entries, then the entries. The whole file is split on the blanks, so
# the entries can be spread over any number of lines.
ReadVectorFile:=function(eFile)
    local LStr, nbRow, TheVect, i;
    if IsExistingFile(eFile)=false then
        Print("Failing to read the file eFile=", eFile, "\n");
        Error("The ReadVectorFile operation did fail");
    fi;
    LStr:=Filtered(SplitString(StringFile(eFile), " \n\t\r"), x->Length(x)>0);
    nbRow:=Int(LStr[1]);
    if nbRow=fail or Length(LStr) <> nbRow + 1 then
        Print("eFile=", eFile, " has ", Length(LStr)-1, " entries\n");
        Error("The vector file is inconsistent with its declared length");
    fi;
    TheVect:=[];
    for i in [1..nbRow]
    do
        Add(TheVect, Rat(LStr[i+1]));
    od;
    return TheVect;
end;

WriteVectorFile:=function(eFile, V)
    local output;
    output:=OutputTextFile(eFile, true);
    SetPrintFormattingStatus(output, false);
    WriteVector(output, V);
    CloseStream(output);
end;

ReadMatrixFile:=function(eFile)
    local is, TheMat;
    if IsExistingFile(eFile)=false then
        Print("Failing to read the file eFile=", eFile, "\n");
        Error("The ReadMatrixFile operation did fail");
    fi;
    is:=InputTextFile(eFile);
    TheMat:=InputStreamMatrix(is);
    CloseStream(is);
    return TheMat;
end;

InputStreamListMatrix:=function(is)
    local line, n_matrix, ListMat, iMat, TheMat;
    line:=ReadLineRed(is);
    n_matrix:=Int(line);
    ListMat:=[];
    for iMat in [1..n_matrix]
    do
        TheMat:=InputStreamMatrix(is);
        Add(ListMat, TheMat);
    od;
    return ListMat;
end;

OutputStreamListMatrix:=function(os, list_m)
    local n_mat, i_mat;
    n_mat:=Length(list_m);
    AppendTo(os, n_mat, "\n");
    for i_mat in [1..n_mat]
    do
        OutputStreamMatrix(os, list_m[i_mat]);
    od;
end;



ReadListMatrixFile:=function(eFile)
    local is, ListMat;
    is:=InputTextFile(eFile);
    ListMat:=InputStreamListMatrix(is);
    CloseStream(is);
    return ListMat;
end;



WriteListMatrixFile:=function(eFile, ListMat)
    local output, eMat;
    output:=OutputTextFile(eFile, true);
    SetPrintFormattingStatus(output, false);
    AppendTo(output, Length(ListMat), "\n");
    for eMat in ListMat
    do
        WriteMatrix(output, eMat);
    od;
    CloseStream(output);
end;

WriteGroupFile:=function(eFile, n, GRP)
  local ListGen, output, eGen, i, j;
  ListGen:=GeneratorsOfGroup(GRP);
  output:=OutputTextFile(eFile, true);
  SetPrintFormattingStatus(output, false);
  AppendTo(output, n, " ", Length(ListGen), "\n");
  for eGen in ListGen
  do
    for i in [1..n]
    do
      j:=OnPoints(i, eGen);
      if j>n then
          Error("We have j=", j, " but n=", n);
      fi;
      AppendTo(output, " ", j-1);
    od;
    AppendTo(output, "\n");
  od;
  CloseStream(output);
end;


# The inverse of WriteGroupFile: the file holds "n n_gen" and then one line
# per generator with the n images, numbered from 0.
ReadGroupFile:=function(eFile)
    local ListLines, LStr, n, n_gen, ListGen, i_gen, eList;
    ListLines:=ReadTextFile(eFile);
    LStr:=Filtered(SplitString(ListLines[1], " "), x->Length(x)>0);
    n:=Int(LStr[1]);
    n_gen:=Int(LStr[2]);
    ListGen:=[];
    for i_gen in [1..n_gen]
    do
        eList:=List(Filtered(SplitString(ListLines[1+i_gen], " "), x->Length(x)>0), x->Int(x)+1);
        if Length(eList)<>n then
            Print("The generator ", i_gen, " has ", Length(eList), " images instead of ", n, "\n");
            Error("Incorrect group file");
        fi;
        Add(ListGen, PermList(eList));
    od;
    return Group(ListGen);
end;

# Read back the "|FAC|=<k>" that the Number output format of
# POLY_dual_description writes.
ParseNbFacet:=function(FileName)
    local ListLines, eLine, eSplit;
    ListLines:=ReadTextFile(FileName);
    for eLine in ListLines
    do
        eSplit:=SplitString(eLine, "=");
        if Length(eSplit)=2 then
            return Int(eSplit[2]);
        fi;
    od;
    return fail;
end;

WriteVector:=function(output, V)
    local eVal;
    AppendTo(output, Length(V), "\n");
    for eVal in V
    do
        AppendTo(output, " ", eVal);
    od;
    AppendTo(output, "\n");
end;

IsIntegralMat:=function(eMat)
  local eLine, eVal;
  for eLine in eMat
  do
    for eVal in eLine
    do
      if IsInt(eVal)=false then
        return false;
      fi;
    od;
  od;
  return true;
end;

RemoveFileIfExist:=function(FileName)
    if IsExistingFile(FileName) then
        RemoveFile(FileName);
    fi;
end;

SaveDataToFile:=function(FileName, OBJ)
  local output;
  Exec("rm -f ", FileName,"\n");
  output:=OutputTextFile(FileName, true);;
  SetPrintFormattingStatus(output, false);
  AppendTo(output, "return ", OBJ, ";\n");
  CloseStream(output);
end;

ListFileDirectory:=function(TheDir)
    local FileOUT, TheCommand, ListFiles;
    FileOUT:=Filename(DirectoryTemporary(), "LSfile");
    TheCommand:=Concatenation("ls ", TheDir, " > ", FileOUT);
    Exec(TheCommand);
    ListFiles:=ReadTextFile(FileOUT);
    RemoveFileIfExist(FileOUT);
    return ListFiles;
end;

ClassicalSporadicLattices:=function(TheName)
    local TheNameRed, dim, TheMat, ListPair, ePair, ListNames, ListGram, len, i;
    if TheName[1]='A' then
        TheNameRed:=TheName{[2..Length(TheName)]};
        dim:=Int(TheNameRed);
        if dim<>fail then
            TheMat:=NullMat(dim,dim);
            for i in [1..dim]
            do
                TheMat[i][i]:=2;
            od;
            for i in [1..dim-1]
            do
                TheMat[i][i+1]:=-1;
                TheMat[i+1][i]:=-1;
            od;
            return TheMat;
        fi;
    fi;
    if TheName[1]='D' then
        TheNameRed:=TheName{[2..Length(TheName)]};
        dim:=Int(TheNameRed);
        if dim<>fail then
            TheMat:=NullMat(dim,dim);
            for i in [1..dim]
            do
                TheMat[i][i]:=2;
            od;
            ListPair:=[[1,3],[2,3]];
            for i in [4..dim]
            do
                Add(ListPair, [i-1,i]);
            od;
            for ePair in ListPair
            do
                TheMat[ePair[1]][ePair[2]]:=-1;
                TheMat[ePair[2]][ePair[1]]:=-1;
            od;
            return TheMat;
        fi;
    fi;
    #
    ListNames:=[];
    ListGram:=[];
    #
    # Hyperbolic plane
    #
    Add(ListNames, "U");
    Add(ListGram, [[0,1],[1,0]]);
    #
    # root lattices
    #
    Add(ListNames, "E6");
    Add(ListGram,
        [[2,1,1,0,1,1],[1,4,1,1,1,3],[1,1,2,1,1,1],
         [0,1,1,2,1,2],[1,1,1,1,2,2],[1,3,1,2,2,4]]);
    #
    Add(ListNames, "E7");
    Add(ListGram,
        [[4,3,2,3,1,1,1],[3,4,3,3,1,1,1],
         [2,3,4,3,2,2,1],[3,3,3,4,2,1,2],[1,1,2,2,2,1,1],
         [1,1,2,1,1,2,0],[1,1,1,2,1,0,2]]);
    #
    Add(ListNames, "E8");
    Add(ListGram, [[2,0,0,0,0,0,1,0],[0,2,-1,0,-1,1,0,1],
                   [0,-1,2,1,0,0,0,-1],[0,0,1,2,0,0,1,-1],
                   [0,-1,0,0,2,-1,1,-1],[0,1,0,0,-1,2,0,0],
                   [1,0,0,1,1,0,2,-1],[0,1,-1,-1,-1,0,-1,2]]);
    #
    Add(ListNames, "ConwaySloane11");
    Add(ListGram, [ [ 60, 5, 5, 5, 5, 5, -12, -12, -12, -12, -7 ],
                    [ 5, 60, 5, 5, 5, 5, -12, -12, -12, -12, -7 ],
                    [ 5, 5, 60, 5, 5, 5, -12, -12, -12, -12, -7 ],
                    [ 5, 5, 5, 60, 5, 5, -12, -12, -12, -12, -7 ],
                    [ 5, 5, 5, 5, 60, 5, -12, -12, -12, -12, -7 ],
                    [ 5, 5, 5, 5, 5, 60, -12, -12, -12, -12, -7 ],
                    [ -12, -12, -12, -12, -12, -12, 60, -1, -1, -1, -13 ],
                    [ -12, -12, -12, -12, -12, -12, -1, 60, -1, -1, -13 ],
                    [ -12, -12, -12, -12, -12, -12, -1, -1, 60, -1, -13 ],
                    [ -12, -12, -12, -12, -12, -12, -1, -1, -1, 60, -13 ],
                    [ -7, -7, -7, -7, -7, -7, -13, -13, -13, -13, 96 ] ]);
    #
    len:=Length(ListNames);
    for i in [1..len]
    do
        if ListNames[i] = TheName then
            return ListGram[i];
        fi;
    od;
    Print("TheName=", TheName, "\n");
    Error("Failed to find the entry in the database");
end;


SpecialPolytopes:=function(TheName)
    local ListNames, ListPoly, i, len;
    #
    ListNames:=[];
    ListPoly:=[];
    #
    Add(ListNames, "G6");
    Add(ListPoly,
[ [ 1, 0, 0, 0, 0, 0, 0 ], [ 1, -1, 0, 0, 0, 0, -1 ], [ 1, 0, -1, 0, 0, 0, -1 ], [ 1, 0, 0, -1, 0, 0, -1 ], [ 1, 0, 0, 0, -1, 0, -1 ],
  [ 1, 0, 0, 0, 0, -1, -1 ], [ 1, 1, 1, 0, 0, 0, 1 ], [ 1, 1, 0, 1, 0, 0, 1 ], [ 1, 1, 0, 0, 1, 0, 1 ], [ 1, 1, 0, 0, 0, 1, 1 ], [ 1, 0, 1, 1, 0, 0, 1 ],
  [ 1, 0, 1, 0, 1, 0, 1 ], [ 1, 0, 1, 0, 0, 1, 1 ], [ 1, 0, 0, 1, 1, 0, 1 ], [ 1, 0, 0, 1, 0, 1, 1 ], [ 1, 0, 0, 0, 1, 1, 1 ],
  [ 1, 1, 1, 1, 1, 1, 3 ], [ 1, 1, 0, 0, 0, 0, 0 ], [ 1, 0, 1, 0, 0, 0, 0 ], [ 1, 0, 0, 1, 0, 0, 0 ], [ 1, 0, 0, 0, 1, 0, 0 ], [ 1, 0, 0, 0, 0, 1, 0 ],
  [ 1, 0, 1, 1, 1, 1, 2 ], [ 1, 1, 0, 1, 1, 1, 2 ], [ 1, 1, 1, 0, 1, 1, 2 ], [ 1, 1, 1, 1, 0, 1, 2 ], [ 1, 1, 1, 1, 1, 0, 2 ] ]);
    #
    Add(ListNames, "24cell");
    Add(ListPoly,
        [ [ 1, -1, -1, 0, 0 ], [ 1, -1, 0, -1, 0 ], [ 1, -1, 0, 0, -1 ], [ 1, -1, 0, 0, 1 ], [ 1, -1, 0, 1, 0 ], [ 1, -1, 1, 0, 0 ], [ 1, 0, -1, -1, 0 ],
          [ 1, 0, -1, 0, -1 ], [ 1, 0, -1, 0, 1 ], [ 1, 0, -1, 1, 0 ], [ 1, 0, 0, -1, -1 ], [ 1, 0, 0, -1, 1 ], [ 1, 0, 0, 1, -1 ], [ 1, 0, 0, 1, 1 ],
          [ 1, 0, 1, -1, 0 ], [ 1, 0, 1, 0, -1 ], [ 1, 0, 1, 0, 1 ], [ 1, 0, 1, 1, 0 ], [ 1, 1, -1, 0, 0 ], [ 1, 1, 0, -1, 0 ], [ 1, 1, 0, 0, -1 ], [ 1, 1, 0, 0, 1 ],
          [ 1, 1, 0, 1, 0 ], [ 1, 1, 1, 0, 0 ] ]);
    #
    len:=Length(ListNames);
    for i in [1..len]
    do
        if ListNames[i] = TheName then
            return ListPoly[i];
        fi;
    od;
    Print("TheName=", TheName, "\n");
    Error("Failed to find the entry in the database");
end;

Hypercube:=function(n)
    local EXT, i, EXTnew, eVert, eVertNew;
    EXT:=[[]];
    for i in [1..n]
    do
        EXTnew:=[];
        for eVert in EXT
        do
            eVertNew:=Concatenation(eVert, [0]);
            Add(EXTnew, eVertNew);
            eVertNew:=Concatenation(eVert, [1]);
            Add(EXTnew, eVertNew);
        od;
        EXT:=EXTnew;
    od;
    return List(EXT, x->Concatenation([1], x));
end;




GetGramMatrixFromString:=function(eStr)
    local ListChar, ListVal, i, GetNumber, eChar, scal, eStrRed;
    ListChar:=[];
    ListVal:=[];
    for i in [0..9]
    do
        Add(ListChar, String(i));
        Add(ListVal, i);
    od;
    GetNumber:=function(eChar)
        local pos;
        pos:=Position(ListChar, eChar);
        if pos=fail then
            return fail;
        fi;
        return ListVal[pos];
    end;
    eChar:=eStr{[1]};
    scal:=GetNumber(eChar);
    if scal=fail then
        return ClassicalSporadicLattices(eStr);
    fi;
    eStrRed:=eStr{[2..Length(eStr)]};
    return scal * ClassicalSporadicLattices(eStrRed);
end;





GetGramMatrixFromListGram:=function(ListGram)
    local dim, GramMat, shift, eGram, locdim, u, v;
    dim:=Sum(List(ListGram, Length));
    GramMat:=NullMat(dim, dim);
    shift:=0;
    for eGram in ListGram
    do
        locdim:=Length(eGram);
        for u in [1..locdim]
        do
            for v in [1..locdim]
            do
                GramMat[shift+u][shift+v]:=eGram[u][v];
            od;
        od;
        shift:=shift+locdim;
    od;
    return GramMat;
end;


GetGramMatrixFromList:=function(eList)
    local ListGram, entry, dim, GramMat, shift, eGram, locdim, u, v;
    ListGram:=[];
    for entry in eList
    do
        if IsString(entry) then
            Add(ListGram, GetGramMatrixFromString(entry));
        else
            Add(ListGram, entry);
        fi;
    od;
    return GetGramMatrixFromListGram(ListGram);
end;




RandomIntegralUnimodularMatrix:=function(n)
    local GetRandomTriangular, GRP, ePerm, eMat1, eMat2, i, j, eMat3;
    GetRandomTriangular:=function()
        local TheMat, i, j;
        TheMat:=NullMat(n, n);
        for i in [1..n]
        do
            TheMat[i][i]:=Random([-1,1]);
            for j in [i+1..n]
            do
                TheMat[i][j]:=Random([-2..2]);
            od;
        od;
        return TheMat;
    end;
    GRP:=SymmetricGroup(n);
    ePerm:=Random(GRP);
    eMat1:=GetRandomTriangular();
    eMat2:=NullMat(n,n);
    for i in [1..n]
    do
        j:=OnPoints(i, ePerm);
        eMat2[i][j]:=1;
    od;
    eMat3:=TransposedMat(GetRandomTriangular());
    return eMat1 * eMat2 * eMat3;
end;

GetFundamentalInfo:=function(d)
  local res, IsCorrect, eSum, eProd, Dval, eQuot, type_tspace;
  res:=d mod 4;
  IsCorrect:=false;
  eSum:=0;
  eProd:=0;
  if res=0 then
    eSum:=0;
    eProd:=-d/4;
    Dval:=-eProd;
    IsCorrect:=true;
    if IsInt((Dval-1)/4)=true or IsInt(Dval/4)=true then
      IsCorrect:=false;
    fi;
  fi;
  if res=1 then
    eQuot:=(1-d)/4;
    eSum:=1;
    eProd:=eQuot;
    IsCorrect:=true;
  fi;
  if d < 0 then
      type_tspace:="ImagQuad";
  else
      type_tspace:="RealQuad";
  fi;
  return rec(eSum:=eSum, eProd:=eProd, IsCorrect:=IsCorrect, type_tspace:=type_tspace);
end;

CorrectnessRealQuadratic:=function(eSum, eProd)
  local TheDiscriminant, ListMult, pos, TheRes;
  if eSum=0 then
    TheDiscriminant:=-eProd;
  else
    TheDiscriminant:=eSum*eSum -4*eProd;
  fi;
  TheRes:=TheDiscriminant mod 4;
  if TheDiscriminant<=0 then
    Print("eSum=", eSum, " eProd=", eProd, " The Field is not real quadratic, impossible to work\n");
    return false;
  fi;
  ListMult:=List(Collected(FactorsInt(TheDiscriminant)), x->x[2]);
  pos:=First(ListMult, x->x mod 2=0);
  if pos<>fail then
    Print("TheDiscriminant=", TheDiscriminant, "\n");
    Print("The Discriminant has a square factor, illegal\n");
    return false;
  fi;
  return true;
end;

