#include <iostream>
#include <string>
#include <fstream>
#include <iomanip> 
#include <cmath>
#include <unordered_map>

#include <OpenMS/config.h>

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/DATASTRUCTURES/String.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/PROCESSING/FILTERING/NLargest.h>
#include <OpenMS/FORMAT/DTAFile.h>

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
      registerInputFile_("spec", "<file>", "", "mzML File with Spectra");
      setValidFormats_("spec", { "mzML" } );
      registerInputFile_("ids", "<file>", "", "idXML File with Identifications");
      setValidFormats_("ids", { "idXML" } );
    }

    void correctRTFromMzML(vector<PeptideIdentification>& pep_IDs, const MSExperiment& exp)
    {
      unordered_map<String, double> rt_map;
      for (const auto &e : exp)
      {
        rt_map[e.getNativeID()] = e.getRT(); // Store RT for each spectrum
      }
      for (auto &p : pep_IDs)
      {
        const String nat_ID = p.getSpectrumReference();
        if(auto it_rt = rt_map.find(nat_ID); it_rt != rt_map.end())
        {
          p.setRT(it_rt->second); // Set RT for each peptide ID
        }
        else
        {
          throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Native ID '" + nat_ID + "' not found in MSExperiment ('" + exp.getLoadedFilePath() + "')");
        }
      }
    }  

    void createSpectraMap(const std::vector<PeptideIdentification>& pep_IDs, std::unordered_map<double, UInt>& spectra_map)
    {
      if(pep_IDs.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide identifications are empty");
      }

      spectra_map.clear();
      for(UInt i = 0; i < pep_IDs.size(); ++i)
      {
        //const double roundedRT = std::round(pep_IDs[i].getRT() * 1000000) / 1000000.0; // Round RT
        const double roundedRT = pep_IDs[i].getRT(); // Round RT
        if(spectra_map.find(roundedRT) == spectra_map.end()){
          spectra_map[roundedRT] = i;
        }
        else throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Multiple peptide identifications for RT " + String(roundedRT));
      }
    }

    void findIdentifiedSpectra(std::vector<pair<UInt, UInt>>& identified_spectra, std::vector<UInt>& unidentified_spectra, std::unordered_map<double, UInt>& spectra_map, MSExperiment& exp)
    {
      if(exp.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "MSExperiment is empty");
      }
      if(spectra_map.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectra map is empty");
      }

      identified_spectra.clear();

      for(UInt i = 0; i < exp.size(); ++i)
      {
        const double roundedRT = exp[i].getRT(); // Round RT
        if(spectra_map.find(roundedRT) != spectra_map.end()) identified_spectra.push_back(make_pair(i, spectra_map[roundedRT]));
        else if (!exp[i].empty()) unidentified_spectra.push_back(i);
      }
    }  

    void findMinMaxMass(const std::vector<UInt>& spectra, double& minMass, double& maxMass, const MSExperiment& exp) {
      // Initialize min and max with extreme values
      minMass = std::numeric_limits<double>::max();
      maxMass = std::numeric_limits<double>::lowest();

      // Iterate through each spectrum
      for (const auto& spec : spectra) 
      {
      const double th = exp[spec].getPrecursors()[0].getMZ();
      const double mass = th * exp[spec].getPrecursors()[0].getCharge();
        if (mass < minMass) minMass = mass;
        if (mass > maxMass) maxMass = mass;
      }
    }

    void createMassBins(const std::vector<UInt>& spectra, std::vector<std::vector<UInt>>& mb, double& oset, const MSExperiment& exp)
      {
        double minMass, maxMass;
        findMinMaxMass(spectra, minMass, maxMass, exp);
        oset = minMass;
        int numBins = ceil((maxMass - minMass) / 0.1);

        // Initialize the vector of vectors
        mb.resize(numBins);
        for (const auto& spec : spectra)
        {
          double dalton = exp[spec].getPrecursors()[0].getMZ() * exp[spec].getPrecursors()[0].getCharge();
          double index = (dalton - oset) / 0.1;
          double exactindex = floor(index); 
          double delta = index - exactindex;
          mb[exactindex].push_back(spec);
          if(delta >= 0.5)
          {
            if(exactindex+1 < mb.size()) { mb[exactindex+1].push_back(spec); }
          }
          else 
          {
            if(exactindex-1 >= 0) { mb[exactindex-1].push_back(spec); }
          }
        }
      }

      bool checkIfAtLeastNPeaksMatch(const MSSpectrum& identified, const MSSpectrum& unidentified, double ModificationMass, int N)
      {
        double error = 0.02;
        int count = 0;
        bool boundary = false;

        for(Size i = 0; i < identified.size(); ++i)
        {
          int checkpoint = 0;
          for(Size j = checkpoint; j < unidentified.size(); ++j) 
          {
            if(count >= N && boundary) return true;
            double delta = identified[i].getMZ() - unidentified[j].getMZ();
            double delta_abs = abs(delta);
            double mod_delta_abs = abs(delta + ModificationMass);
            if(delta_abs <= error)
            {
              count++;
              checkpoint = j;
              break;
            }
            if(mod_delta_abs <= error)
            {
              boundary = true;
              ++count;
              checkpoint = j;
              break;
            }
          }
        }

        if(count >= N && boundary) return true;
        return false;
      }

    ExitCodes main_(int, const char **) override
    {
      String spec = getStringOption_("spec");
      String ids = getStringOption_("ids");

      cout << "Loading files..." << endl;
      MSExperiment exp;
      MzMLFile file;
      file.getOptions().addMSLevel(2); //Only access MS2 spectra
      file.load(spec, exp);

      vector<ProteinIdentification> protein_ids;
      vector<PeptideIdentification> peptide_ids;
      IdXMLFile().load(ids, protein_ids, peptide_ids);
      IDFilter::removeDuplicatePeptideHits(peptide_ids, true);
      IDFilter::removeEmptyIdentifications(peptide_ids);

      cout << "Filtering Peak Map..." << endl;
      NLargest nl(5);
      nl.filterPeakMapByWindow(exp, 100);

      cout << "Correcting RT..." << endl;
      correctRTFromMzML(peptide_ids, exp); //temp: Correct RT in peptide IDs using MzML file

      cout << "Filtering Unidentified Spectra..." << endl;
      unordered_map<double, UInt> rt_spectra_map; 
      createSpectraMap(peptide_ids, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment

      vector<UInt> unidentified_spectra;
      vector<pair<UInt, UInt>> identified_spectra;
      findIdentifiedSpectra(identified_spectra, unidentified_spectra, rt_spectra_map, exp); //Find identified and unidentified spectra using spectra_map

      unordered_map<const ResidueModification*, Size> modification_count;

      cout << "Creating Mass Bins..." << endl;
      vector<vector<UInt>> mass_bins;
      double offset;
      createMassBins(unidentified_spectra, mass_bins, offset, exp); //Create mass bins for unidentified spectra

      cout << "Loading Modifications..." << endl;
      ModificationsDB* mod_db_ptr = ModificationsDB::initializeModificationsDB("CHEMISTRY/unimod.xml", String(""), String(""));
      vector<String> mod_names;
      vector<const ResidueModification*> mods; 
      mod_db_ptr->getAllSearchModifications(mod_names);

      for(auto &i : mod_names)
      {
        mods.push_back(mod_db_ptr->getModification(i));
      }

      cout << "Finding Dependent Peptides..." << endl;
      #pragma omp parallel for num_threads(32)
      for(auto &i : identified_spectra)
      {
        double spec_mass = exp[i.first].getPrecursors()[0].getMZ() * exp[i.first].getPrecursors()[0].getCharge();
        for(auto &mod : mods)
        {
          double mass = spec_mass + mod->getDiffMonoMass() - offset;
          int index = floor(mass/0.1);

          if(index < mass_bins.size() && index >= 0)
          {
            if(mass_bins[index].size() > 0)
            {
              for(auto &u : mass_bins[index])
              {
                double mass_delta = spec_mass - (exp[u].getPrecursors()[0].getMZ() * exp[u].getPrecursors()[0].getCharge());
                if(checkIfAtLeastNPeaksMatch(exp[i.first], exp[u], mass_delta, 25))
                {
                  {
                    if(modification_count.find(mod) == modification_count.end())
                    {
                      modification_count[mod] = 1;
                      break;
                    }
                    else
                    {
                      modification_count[mod] += 1;
                      break;
                    }
                  }
                }
              }
            }
          }
        }

        // for(Size j = 0; j < mass_bins.size(); ++j)
        // {
        //   double mass = i.first->getPrecursors()[0].getMZ();
        //   double delta_mass = mass - ((j * 0.1) + offset);
        //   if((mass + delta_mass >= offset) && 
        //      (mass + delta_mass <= offset + mass_bins.size())) // Check If Spectra with Modification could be located in mass bins and if there are spectra in corresponding bin
        //   {
        //   const vector<const ResidueModification*> mods = mod_db_ptr->getAllModificationByDiffMonoMass(delta_mass, 0.1); // Get all modifications that correspond to the delta mass width of the bin
        //     for(auto &u : mass_bins[j])
        //     {
        //       for(auto &mod : mods)
        //       {   
        //         if(checkIfAtLeastNPeaksMatch(*i.first, *u, mod->getDiffMonoMass(), 4))
        //         {
        //           if(modification_count.find(mod) == modification_count.end())
        //           {
        //             modification_count[mod] = 1;
        //           }
        //           else
        //           {
        //             modification_count[mod] += 1/mods.size();
        //           }
        //         }
        //       }
        //     }
        //   }
        // }
    }
      ofstream log_file("/storage/mi/malek01/BSCModPep/log.tsv");
      ofstream csv_file("/storage/mi/malek01/BSCModPep/modcount.csv");
      vector<pair<const ResidueModification*, Size>> sorted_modification_count (modification_count.begin(), modification_count.end());
      sort(sorted_modification_count.begin(), sorted_modification_count.end(), [](const pair<const ResidueModification*, Size>& a, const pair<const ResidueModification*, Size>& b) { return a.second > b.second; });

      // Remove duplicate modifications
      vector<pair<const ResidueModification*, Size>> unique_modifications;
      for (const auto& mod : sorted_modification_count) {
        bool duplicate = false;
        for (const auto& unique_mod : unique_modifications) {
          if (mod.first->getFullName() == unique_mod.first->getFullName()) {
            duplicate = true;
            break;
          }
        }
        if (!duplicate) {
          unique_modifications.push_back(mod);
        }
      }

      // Output unique modifications
      log_file << "Modification\tMass Shift\tPSMs\n";
      for (const auto& mod : unique_modifications) {
        log_file << mod.first->getFullName() << "\t" << mod.first->getDiffMonoMass() << "\t" << mod.second << "\n";
        csv_file << mod.first->getDiffMonoMass() << "," << mod.second << "\n";
      }
    }
};

int main(int argc, const char **argv)
{
  TOPPModPeptide tool;
  return tool.main(argc, argv);
}

// 