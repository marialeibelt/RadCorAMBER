// Usage: root -l -b -q 'compare_legacy.C+("PHAST_old_u300.root","PHAST_new_u300.root")'
// Compare every branch of the original u300 tree with the same-named branch
// of the extended tree, entry by entry (bitwise for numbers).
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TBranch.h>
#include <cstdio>

void compare_legacy(const char* origFile, const char* newFile)
{
    TFile fo(origFile), fn(newFile);
    TTree* to = (TTree*)fo.Get("UserEvent300/PRM");
    TTree* tn = (TTree*)fn.Get("UserEvent300/PRM");
    printf("orig: %lld entries %d branches | new: %lld entries %d branches\n", to->GetEntries(),
           to->GetListOfBranches()->GetEntries(), tn->GetEntries(), tn->GetListOfBranches()->GetEntries());
    int nBad = 0, nChecked = 0;
    for (TObject* ob : *to->GetListOfBranches()) {
        TBranch* bo = (TBranch*)ob;
        TBranch* bn = tn->GetBranch(bo->GetName());
        if (!bn) { printf("MISSING in new: %s\n", bo->GetName()); nBad++; continue; }
        TLeaf* lo = (TLeaf*)bo->GetListOfLeaves()->At(0);
        TLeaf* ln = (TLeaf*)bn->GetListOfLeaves()->At(0);
        if (std::string(lo->GetTypeName()) != ln->GetTypeName()) {
            printf("TYPE differs: %s %s vs %s\n", bo->GetName(), lo->GetTypeName(), ln->GetTypeName()); nBad++;
        }
        long ndiff = 0;
        for (Long64_t i = 0; i < to->GetEntries(); ++i) {
            bo->GetEntry(i); bn->GetEntry(i);
            if (lo->GetValue() != ln->GetValue()) ndiff++;
        }
        nChecked++;
        if (ndiff) { printf("VALUES differ: %s in %ld entries\n", bo->GetName(), ndiff); nBad++; }
    }
    printf("checked %d legacy branches, problems: %d\n", nChecked, nBad);
}
