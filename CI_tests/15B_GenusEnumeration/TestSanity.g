Read("../common.g");
Read("../access_points.g");
Read("charpoly_tables.g");
Print("Beginning of TestSanity\n");

# The table sanity_tests.txt of the family sanity (charpoly_tables.g).
CharPolyTableConclusion(CharPolyTableTest("sanity_tests.txt", "sanity", false));
