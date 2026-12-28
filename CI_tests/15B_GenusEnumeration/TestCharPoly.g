Read("../common.g");
Read("../access_points.g");
Read("charpoly_tables.g");
Print("Beginning of TestCharPoly\n");

# The table charpoly_tests_ci.txt of the family charpoly (charpoly_tables.g).
CharPolyTableConclusion(CharPolyTableTest("charpoly_tests_ci.txt", "charpoly", false));
