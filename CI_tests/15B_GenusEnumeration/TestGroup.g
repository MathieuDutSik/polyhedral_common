Read("../common.g");
Read("../access_points.g");
Read("charpoly_tables.g");
Print("Beginning of TestGroup\n");

# The table group_tests_ci.txt of the family group (charpoly_tables.g).
CharPolyTableConclusion(CharPolyTableTest("group_tests_ci.txt", "group", false));
