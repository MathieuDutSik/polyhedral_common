Read("../common.g");
Read("../access_points.g");
Read("charpoly_tables.g");
Print("Beginning of TestHomCount\n");

# The table homcount_tests.txt of the family homcount (charpoly_tables.g).
CharPolyTableConclusion(CharPolyTableTest("homcount_tests.txt", "homcount", true));
