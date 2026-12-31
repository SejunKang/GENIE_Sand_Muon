void CalculateProb(char* input) {
	TFile *file = new TFile(input);
    TTree *tree = (TTree*) file -> Get("tree");

    double prob;
    double ccFrac;
    int n_part;
    int lep_idx;
    int pdg[2048];
    int isCC;

    tree -> SetBranchAddress("prob", &prob);
    tree -> SetBranchAddress("n_part", &n_part);
    tree -> SetBranchAddress("pdg", &pdg);
    tree -> SetBranchAddress("lep_idx", &lep_idx);
    tree -> SetBranchAddress("isCC", &isCC);
    int n = tree -> GetEntries();
    double sum = 0.0;

    for (int i = 0; i < n; i++) {
        tree -> GetEntry(i);

        if (lep_idx < 0 || lep_idx >= n_part) continue;
        if (isCC == 1 && pdg[lep_idx] == 13) sum += prob;
    

    std::cout << "Expected number of CC muons: " << sum << std::endl;
}