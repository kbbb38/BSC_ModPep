#include <iostream>
#include <string>
#include <fstream>

#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/DATASTRUCTURES/String.h>
#include <OpenMS/MATH/STATISTICS/Histogram.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>

using namespace OpenMS;
using namespace std;

class TOPPModPeptide : public TOPPBase
{
  public:
    TOPPModPeptide() : TOPPBase("ModPeptide", "Check for possible modified peptides in dataset after identification", false)
    {
    }

  protected:
    void registerOptionsAndFlags_() override
    {
      registerInputFile_("identification", "<file>", "", "idXML File with Identification");
      setValidFormats_("identification", { "idXML" } );
    }

    int countModifications(const PeptideHit& hit, const set<String> mods){
    int count = 0;
    const AASequence& seq = hit.getSequence();
    for (Size i = 0; i < seq.size(); ++i){
        if (seq[i].isModified()){
          const String mod_name = seq[i].getModification()->getFullId();
          if (mods.count(mod_name) > 0)
            ++count;
        }
    }
    if (seq.hasNTerminalModification()) {
        const String mod_name = seq.getNTerminalModification()->getFullId();
        if (mods.count(mod_name) > 0)
            ++count;
    }
    if (seq.hasCTerminalModification()) {
        const String mod_name = seq.getCTerminalModification()->getFullId();
        if (mods.count(mod_name) > 0)
            ++count;
    }
    return count;
    }

    ExitCodes main_(int, const char **) override
    {
      String id_file = getStringOption_("identification");
      vector<ProteinIdentification> protein_ids;
      vector<PeptideIdentification> peptide_ids;

      IdXMLFile().load(id_file, protein_ids, peptide_ids);

      set<String> mods;
      vector<PeptideIdentification> no_mod_peptide_ids = peptide_ids;
      IDFilter::removePeptidesWithMatchingModifications(no_mod_peptide_ids, mods);

      vector<PeptideIdentification> mod_peptide_ids = peptide_ids;
      mods.insert("Acetyl (Protein N-term)");
      mods.insert("Oxidation (M)");
      IDFilter::removePeptidesWithMatchingModifications(mod_peptide_ids, mods);
      mods.clear();
      mods.insert("Deamidated (N)");
      mods.insert("Deamidated (Q)"); 
      IDFilter::keepPeptidesWithMatchingModifications(mod_peptide_ids, mods);
      
      unordered_map<int, vector<double>> RT_deltas;
      for(u_long i = 0; i < no_mod_peptide_ids.size(); i++){
          if(no_mod_peptide_ids[i].getHits().size() > 0){
              vector<PeptideIdentification> temp_mod_peptide_ids = mod_peptide_ids;
              vector<PeptideIdentification> seq;
              seq.push_back(no_mod_peptide_ids[i]);

              IDFilter::keepPeptidesWithMatchingSequences(temp_mod_peptide_ids, seq, true);

              cout << '\r' << i << " out of " << no_mod_peptide_ids.size() << flush;

              for(auto pep : temp_mod_peptide_ids){
                  if((pep.getHits().size() > 0) && (pep.getHits()[0].getCharge() == no_mod_peptide_ids[i].getHits()[0].getCharge())){
                      int mods_num = countModifications(pep.getHits()[0], mods);
                      if(RT_deltas.find(mods_num) == RT_deltas.end()){
                          std::vector<double> v = {pep.getRT() - no_mod_peptide_ids[i].getRT()};
                          RT_deltas[mods_num] = v; 
                      }
                      else{
                          RT_deltas[mods_num].push_back(pep.getRT() - no_mod_peptide_ids[i].getRT());
                      }
                  }
              }
          }
      }
      log_file.close();

      // Open a file to write
      std::ofstream outfile("/Users/kilianmalek/Desktop/BSCModPep/Visuals/Dependent_Search/NEw/RT/b1948_Deamidation.csv");

      // Write data to file in CSV format
      if (outfile.is_open()) {
          for (const auto& pair : RT_deltas) {
              outfile << pair.first << ","; // Write the key
              for (size_t i = 0; i < pair.second.size(); ++i) {
                  outfile << pair.second[i]; // Write the vector elements
                  if (i < pair.second.size() - 1) {
                      outfile << ","; // Comma between elements
                  }
              }
              outfile << "\n"; // New line for the next key-value pair
          }
          outfile.close();
      } else {
          std::cerr << "Unable to open file for writing" << std::endl;
      }
      return EXECUTION_OK;
  }
}

int main(int argc, const char **argv)
{
  TOPPModPeptide tool;
  return tool.main(argc, argv);
}