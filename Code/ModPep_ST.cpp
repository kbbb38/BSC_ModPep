#include <iostream>
#include <string>
#include <fstream>
#include <iomanip> 
#include <cmath>
#include <unordered_map>
#include <algorithm>
#include <regex>

#include <OpenMS/config.h>

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/DATASTRUCTURES/String.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/PROCESSING/FILTERING/NLargest.h>
#include <OpenMS/FORMAT/DTAFile.h>
#include <OpenMS/DATASTRUCTURES/Matrix.h>
#include <OpenMS/ML/SVM/SimpleSVM.h>
#include <OpenMS/PROCESSING/DEISOTOPING/Deisotoper.h>
#include <OpenMS/FORMAT/MzTab.h>
#include <OpenMS/FORMAT/MzTabFile.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/FORMAT/DTAFile.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>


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
      registerInputFile_("masked", "<file>", "", "idXML File with Masked Identifications");
      setValidFormats_("masked", { "idXML" } );
      registerInputFile_("tab", "<file>", "", "mzTab File with Identifications");
      setValidFormats_("tab", { "mzTab" } );
    }

    void correctRTFromMzML(std::vector<PeptideIdentification>& pep_IDs, const MSExperiment& exp)
    {
      std::unordered_map<String, double> rt_map;
      for (const auto &e : exp)
      {
        if(e.getMSLevel() == 2) rt_map[e.getNativeID()] = e.getRT(); // Store RT for each spectrum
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
          //throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Native ID '" + nat_ID + "' not found in MSExperiment ('" + exp.getLoadedFilePath() + "')");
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

    void findMinMaxMass(const MSSpectrum& spec, double& minMass, double& maxMass) {
      // Initialize min and max with extreme values
      minMass = std::numeric_limits<double>::max();
      maxMass = std::numeric_limits<double>::lowest();

      // Iterate through each spectrum
      for (const auto& p : spec) 
      {
        const double mass = p.getMZ();
        if (mass < minMass) minMass = mass;
        if (mass > maxMass) maxMass = mass;
      }
    }

    double createMassBins(const MSSpectrum& spec, std::vector<Size>& mb)
      {
      double minMass, maxMass;
      findMinMaxMass(spec, minMass, maxMass);
      int numBins = ceil((maxMass - minMass) / 0.3);

      // Initialize the vector of vectors
      mb.resize(numBins, 0);
      for (Size p = 0; p < spec.size(); ++p)
      {
        const double mass = spec[p].getMZ();
        const int index = floor((mass - minMass) / 0.3);
        mb[index] = p;
      }
      return minMass;
    }

    double countSequenceTags(const MSSpectrum& spec, const std::vector<Size> mb, double minMass)
    {
      std::vector<std::string> AA = {"A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"};
      ResidueDB* r = ResidueDB::getInstance();
      double count = 0;

      for (Size p = 0; p < spec.size(); ++p)
      {
        const double mass = spec[p].getMZ();
        
        for (const auto& aa : AA) 
        {
          const double residueMass = r->getResidue(aa)->getMonoWeight(Residue::ResidueType::Internal);
          const double residuemZ = residueMass; //If other Charge than 1 is used, this needs to be adjusted
          const double tagMass = mass + residuemZ;
          const double tag_index = floor((tagMass - minMass) / 0.3);

          if(tag_index > mb.size() - 1) break;

          if(mb[tag_index] ||
            (tag_index > 0 && mb[tag_index - 1]) ||
            (mb[tag_index + 1]))
          {
            ++count;
            break;
          }
        }
      }
      return count;
    }

    bool checkIfMasked(const UInt peptide_id, const UInt spectrum, const std::vector<std::pair<UInt, UInt>>& identified_spectra, const std::vector<PeptideIdentification>& masked_peptide_ids, const std::vector<PeptideIdentification>& peptide_ids)
    {
      for(auto const &pi : identified_spectra)
      {
        if(pi.first == spectrum && peptide_ids[pi.second].getHits()[0].getSequence() != masked_peptide_ids[peptide_id].getHits()[0].getSequence()) return true;
      }
      return false;
    }

    ExitCodes main_(int, const char **) override
    {
      const String spec = getStringOption_("spec");
      const String ids = getStringOption_("ids");
      const String masked = getStringOption_("masked");

      std::cout << "Loading files... \n";

      MSExperiment exp;
      MzMLFile file;
      file.load(spec, exp);
  
      NLargest nl(5);
      nl.filterPeakMapByWindow(exp, 100);
      std::cout << "...mzML done...";
      
      std::vector<ProteinIdentification> protein_ids;
      std::vector<PeptideIdentification> peptide_ids;
      IdXMLFile().load(masked, protein_ids, peptide_ids);

      std::vector<ProteinIdentification> masked_protein_ids;
      std::vector<PeptideIdentification> masked_peptide_ids;
      IdXMLFile().load(ids, masked_protein_ids, masked_peptide_ids);
      std::cout << "idXML done...";

      std::cout << "Correcting RT from mzML... \n";
      correctRTFromMzML(peptide_ids, exp); // temp!!
      correctRTFromMzML(masked_peptide_ids, exp);

      std::cout << "Matching Spectra and Identifications... \n";
      // RT PeptideIdentification
      std::unordered_map<double, UInt> rt_spectra_map; 
      createSpectraMap(masked_peptide_ids, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment

      // MSSpectrum 
      std::vector<UInt> unidentified_spectra;
      // MSSpectrum PeptideIdentification
      std::vector<std::pair<UInt, UInt>> masked_identified_spectra;
      findIdentifiedSpectra(masked_identified_spectra, unidentified_spectra, rt_spectra_map, exp); //Find identified and unidentified spectra using spectra_map

      createSpectraMap(peptide_ids, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment
      std::vector<std::pair<UInt, UInt>> identified_spectra;
      findIdentifiedSpectra(identified_spectra, unidentified_spectra, rt_spectra_map, exp);

      // AASequence seq = AASequence::fromString(".TESTPEPTIDE.");
      // TheoreticalSpectrumGenerator spec_gen;
      // Param params;
      // params.setValue("add_b_ions", "true");
      // params.setValue("add_y_ions", "false");
      // params.setValue("add_first_prefix_ion", "true");
      // spec_gen.setParameters(params);
      // MSSpectrum theo_spec;
      // theo_spec.push_back(Peak1D(105.0, 100.0));
      // theo_spec.push_back(Peak1D(146.3, 100.0));
      // theo_spec.push_back(Peak1D(153.0, 100.0));
      // theo_spec.push_back(Peak1D(247.8, 100.0));
      // theo_spec.push_back(Peak1D(449.4, 100.0));
      // theo_spec.push_back(Peak1D(530.6, 100.0));
      // theo_spec.push_back(Peak1D(673.1, 100.0));
      // theo_spec.push_back(Peak1D(904.0, 100.0));
      // theo_spec.push_back(Peak1D(958.7, 100.0));
      // theo_spec.push_back(Peak1D(1074.1, 100.0));

      // spec_gen.getSpectrum(theo_spec, seq, 1, 1);
      // MSExperiment exp;
      // exp.addSpectrum(theo_spec);
      // std::vector<std::pair<UInt, UInt>> masked_identified_spectra;
      // masked_identified_spectra.push_back(make_pair(0, 0));

      ofstream out("/storage/mi/malek01/BSCModPep/coverage.txt");
      for(auto const &is : masked_identified_spectra)
      { 
        std::vector<Size> mass_bins;
        double minMass = createMassBins(exp[is.first], mass_bins); 
        double spectrum_size = exp[is.first].getPrecursors()[0].getMZ() * exp[is.first].getPrecursors()[0].getCharge();
        double count = countSequenceTags(exp[is.first], mass_bins, minMass) / spectrum_size;
        out << count << " " << masked_peptide_ids[is.second].getHits()[0].getScore() << " " << checkIfMasked(is.second, is.first, identified_spectra, masked_peptide_ids, peptide_ids) << endl;
      }

      return EXECUTION_OK;
    }
};

int main(int argc, const char **argv)
{
  TOPPModPeptide tool;
  return tool.main(argc, argv);
}

