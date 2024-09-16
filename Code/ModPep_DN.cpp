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

using namespace OpenMS;
using namespace std;

class TOPPModPeptide : public TOPPBase
{
  public:
    TOPPModPeptide() : TOPPBase("ModPeptide", "Check for possible modified peptides in dataset after identification", false)
    {
    }

  protected:
    struct SpectrumIDMatches
    {
      UInt spec_index;
      UInt id_index;
      UInt de_novo_index;

      SpectrumIDMatches(UInt spec_index, UInt id_index, UInt de_novo_index) : spec_index(spec_index), id_index(id_index), de_novo_index(de_novo_index) {}
    };

    struct PlotData
    {
      UInt reference;
      double coverage;
      double fdr_score;
      bool is_masked;

      PlotData(UInt reference, double coverage, double fdr_score, bool is_masked) : reference(reference), coverage(coverage), fdr_score(fdr_score), is_masked(is_masked) {}
    };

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

    void findIdentifiedSpectra(std::vector<SpectrumIDMatches>& spectrum_id_matches, std::vector<UInt>& unidentified_spectra, const std::unordered_map<double, UInt>& spectra_map, MSExperiment& exp)
    {
      if(exp.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "MSExperiment is empty");
      }
      if(spectra_map.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectra map is empty");
      }

      spectrum_id_matches.clear();
      unidentified_spectra.clear();

      for(UInt i = 0; i < exp.size(); ++i)
      {
        if(exp[i].getMSLevel() == 2)
        {
          // const double roundedRT = std::round(exp[i].getRT() * 1000000) / 1000000.0; // Round RT
          const double roundedRT = exp[i].getRT(); // Round RT
          if(spectra_map.find(roundedRT) != spectra_map.end()) spectrum_id_matches.push_back(SpectrumIDMatches(i, spectra_map.at(roundedRT), 0)); 
          else if (!exp[i].empty()) unidentified_spectra.push_back(i);
        }
      }
    }

    void findIdentifiedSpectra(std::vector<std::pair<UInt, UInt>>& spectrum_id_matches, std::vector<UInt>& unidentified_spectra, const std::unordered_map<double, UInt>& spectra_map, MSExperiment& exp)
    {
      if(exp.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "MSExperiment is empty");
      }
      if(spectra_map.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectra map is empty");
      }

      spectrum_id_matches.clear();
      unidentified_spectra.clear();

      for(UInt i = 0; i < exp.size(); ++i)
      {
        if(exp[i].getMSLevel() == 2)
        {
          // const double roundedRT = std::round(exp[i].getRT() * 100000) / 100000.0; // Round RT
          const double roundedRT = exp[i].getRT(); // Round RT
          if(spectra_map.find(roundedRT) != spectra_map.end()) spectrum_id_matches.push_back(make_pair(i, spectra_map.at(roundedRT))); 
          else if (!exp[i].empty()) unidentified_spectra.push_back(i);
        }
      }
    }

    void matchUnidentifiedSpectra(std::vector<std::pair<UInt, UInt>>& de_novo_identifications, const std::vector<UInt>& unidentified_spectra, const MzTabPSMSectionRows& mzTab_peptide_row)
    {
      if(unidentified_spectra.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unidentified spectra are empty");
      }

      de_novo_identifications.clear();
      for(UInt i = 0; i < mzTab_peptide_row.size(); ++i)
      {
        String spectrum_ref = mzTab_peptide_row[i].spectra_ref.getSpecRef();
        size_t pos = spectrum_ref.find('=');
        std::string int_str = spectrum_ref.substr(pos + 1);
        int unidentified_int = std::stoi(int_str) - 1;
        de_novo_identifications.push_back(make_pair(unidentified_int, i));
      }
    }

    void matchAllSpectra(std::vector<SpectrumIDMatches>& spectrum_id_matches, const MzTabPSMSectionRows& mzTab_peptide_row)
    {
      for(UInt i = 0; i < mzTab_peptide_row.size(); ++i)
      {
        String spectrum_ref = mzTab_peptide_row[i].spectra_ref.getSpecRef();
        size_t pos = spectrum_ref.find('=');
        std::string int_str = spectrum_ref.substr(pos + 1);
        UInt unidentified_int = std::stoi(int_str) - 1;
        
        for(UInt j = 0; j < spectrum_id_matches.size(); ++j)
        {
          if(spectrum_id_matches[j].spec_index == unidentified_int)
          {
            spectrum_id_matches[j].de_novo_index = i;
            break;
          }
        }
      }
    }

    // Only works on models with no C-Terminal Modifications, which is the case for the Casanovo standard model
    AASequence getAASequence(const String& sequence)
    {
      std::string tmp = ".";
      bool entered_mod = false;
      for(auto const &c : sequence)
      {
        if(std::isalpha(c) && !entered_mod) tmp += c;
        else if(std::isalpha(c) && entered_mod)
        {
          entered_mod = false;
          tmp = tmp + ']' + c;
        }
        else if(c == '+' || c == '-')
        {
          entered_mod = true;
          tmp = tmp + '[' + c;
        }
        else tmp += c;
      }
      if(isdigit(tmp.back())) tmp += ']';
      return AASequence::fromString(tmp);
    }

    MSSpectrum generateSpectrum(const AASequence& peptide_seq, const double precursor_charge)
    {
      TheoreticalSpectrumGenerator spec_gen;
      Param params;
      params.setValue("add_b_ions", "true");
      params.setValue("add_y_ions", "true");
      params.setValue("add_first_prefix_ion", "true");
      params.setValue("add_losses", "true");
      params.setValue("add_abundant_immonium_ions", "true");
      spec_gen.setParameters(params);

      MSSpectrum theo_spec;
      spec_gen.getSpectrum(theo_spec, peptide_seq, 1, precursor_charge - 1);
      return theo_spec;
    }
    
    double computeIntensityCoverage(const MSSpectrum& spec1, const MSSpectrum& spec2)
    {
      double total_intensity = 0; 
      for(auto const &p : spec1) total_intensity += p.getIntensity();

      // compute shared b/y ions in two sorted ranges
      auto setIntersectionCount = [](auto first1, auto last1, auto first2, auto last2) -> Size
      {
        double intensity = 0.0;
        while (first1 != last1 && first2 != last2)
        {
          auto val1 = int(first1->getMZ() / 1.3);
          auto val2 = int(first2->getMZ() / 1.3);
          if (val1 < val2) ++first1;
          else
          {
            if (val1 == val2)
            {
              if(first1 != last1) intensity += first1->getIntensity();
              ++first1;
            }
            ++first2;
          }
        }
        return intensity;
      };
      auto intensity = setIntersectionCount(spec1.begin(), spec1.end(), spec2.begin(), spec2.end());
      return intensity / total_intensity;
    }

    double computeIntensityCoverageOUT(const MSSpectrum& spec1, const MSSpectrum& spec2)
    {
      double total_intensity = 0; 
      for(auto const &p : spec1) total_intensity += p.getIntensity();

      // compute shared b/y ions in two sorted ranges
      auto setIntersectionCount = [](auto first1, auto last1, auto first2, auto last2) -> Size
      {
        ofstream out2("/storage/mi/malek01/BSCModPep/why.txt");
        double intensity = 0.0;
        while (first1 != last1 && first2 != last2)
        {
          auto val1 = int(first1->getMZ() / 1.3);
          auto val2 = int(first2->getMZ() / 1.3);
          out2 << "Val1: " << val1 << " Val2: " << val2 << endl;
          if (val1 < val2) ++first1;
          else
          {
            if (val1 == val2)
            {
              if(first1 != last1) intensity += first1->getIntensity();
              ++first1;
              out2 << "Intensity: " << first1->getIntensity() << endl;
            }
            ++first2;
          }
        }
        return intensity;
      };
      auto intensity = setIntersectionCount(spec1.begin(), spec1.end(), spec2.begin(), spec2.end());
      return intensity / total_intensity;
    }

    double calculateCoverage(const MSSpectrum& spec, MzTabPSMSectionRow& mzTab_peptide_row)
    {
      AASequence peptide_seq = getAASequence(mzTab_peptide_row.sequence.get());
      MSSpectrum theo_spec = generateSpectrum(peptide_seq, spec.getPrecursors()[0].getCharge());
      double coverage = computeIntensityCoverage(spec, theo_spec);
      return coverage;
    }

    bool checkIfMasked(const UInt peptide_id, const UInt spectrum, const std::vector<std::pair<UInt, UInt>>& spectrum_masked_match, const std::vector<PeptideIdentification>& peptide_ids, const std::vector<PeptideIdentification>& masked_peptide_ids)
    {
      for(auto const &smm : spectrum_masked_match)
      {
        if(smm.first == spectrum && masked_peptide_ids[smm.second].getHits()[0].getSequence() != peptide_ids[peptide_id].getHits()[0].getSequence()) return true;
      }
      return false;
    }

    ExitCodes main_(int, const char **) override
    {
      const String spec = getStringOption_("spec");
      const String ids = getStringOption_("ids");
      const String tab = getStringOption_("tab");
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
      IdXMLFile().load(ids, protein_ids, peptide_ids);

      std::vector<ProteinIdentification> masked_protein_ids;
      std::vector<PeptideIdentification> masked_peptide_ids;
      IdXMLFile().load(masked, masked_protein_ids, masked_peptide_ids);

      std::cout << "idXML done...";

      MzTab mztab;
      MzTabFile().load(tab, mztab);
      MzTabPSMSectionRows mzTab_peptide_rows = mztab.getPSMSectionRows();

      std::cout << "mzTab done...\n";

      std::cout << "Correcting RT from mzML... \n";
      correctRTFromMzML(peptide_ids, exp); // temp!!
      correctRTFromMzML(masked_peptide_ids, exp);

      std::cout << "Matching Spectra and Identifications... \n";
      // RT PeptideIdentification
      std::unordered_map<double, UInt> rt_spectra_map; 
      createSpectraMap(peptide_ids, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment

      // MSSpectrum 
      std::vector<UInt> unidentified_spectra;
      std::vector<SpectrumIDMatches> spectrum_id_matches;
      findIdentifiedSpectra(spectrum_id_matches, unidentified_spectra, rt_spectra_map, exp); //Find identified and unidentified spectra using spectra_map

      matchAllSpectra(spectrum_id_matches, mzTab_peptide_rows); //Match spectra with de novo identifications

      std::vector<std::pair<UInt, UInt>> spectrum_masked_match;
      createSpectraMap(masked_peptide_ids, rt_spectra_map);
      findIdentifiedSpectra(spectrum_masked_match, unidentified_spectra, rt_spectra_map, exp);

      cout << "Generating Plot Data... \n";
      std::vector<PlotData> plot_data;
      for(UInt i = 0; i < spectrum_id_matches.size(); ++i)
      {
        SpectrumIDMatches sim = spectrum_id_matches[i];
        const double coverage = calculateCoverage(exp[sim.spec_index], mzTab_peptide_rows[sim.de_novo_index]);
        const double fdr_score = peptide_ids[sim.id_index].getHits()[0].getScore();
        // const double fdr_score = mzTab_peptide_rows[sim.de_novo_index].search_engine_score[1].get();
        const bool is_masked = checkIfMasked(sim.id_index, sim.spec_index, spectrum_masked_match, peptide_ids, masked_peptide_ids);
        plot_data.push_back(PlotData(i, coverage, fdr_score, is_masked));
      }

      ofstream out("/storage/mi/malek01/BSCModPep/coverage.txt");

      // for(auto const &pd : plot_data)
      // {
      //   out << pd.coverage << " " << pd.fdr_score << " " << pd.is_masked << endl;
      // }
      for(auto const &pd : plot_data)
      {
        if(pd.coverage > 0.7 && pd.is_masked)
        {
          out << "Coverage: " << pd.coverage << " FDR: " << pd.fdr_score << " Masked: " << pd.is_masked << endl;
          out << "De Novo Sequence: " << mzTab_peptide_rows[spectrum_id_matches[pd.reference].de_novo_index].sequence.get() << endl;
          out << "Search Sequence: " << peptide_ids[spectrum_id_matches[pd.reference].id_index].getHits()[0].getSequence() << endl;

          for(auto const &p : spectrum_masked_match)
          {
            if(p.first == spectrum_id_matches[pd.reference].spec_index)
            {
              // AASequence peptide_seq = masked_peptide_ids[p.second].getHits()[0].getSequence();
              // MSSpectrum theo_spec = generateSpectrum(peptide_seq, exp[spectrum_id_matches[pd.reference].spec_index].getPrecursors()[0].getCharge());
              // DTAFile().store("/storage/mi/malek01/BSCModPep/theo_spec.dta", theo_spec);
              out << "Modified Sequence: " << masked_peptide_ids[p.second].getHits()[0].getSequence() << " " << endl;
              break;
            }
          }

          AASequence peptide_seq = getAASequence(mzTab_peptide_rows[spectrum_id_matches[pd.reference].de_novo_index].sequence.get());
          out << "Theoretical Sequence: " << peptide_seq.toString() << endl;
          MSSpectrum theo_spec = generateSpectrum(peptide_seq, exp[spectrum_id_matches[pd.reference].spec_index].getPrecursors()[0].getCharge());
          cout << computeIntensityCoverageOUT(exp[spectrum_id_matches[pd.reference].spec_index], theo_spec) << endl;
          DTAFile().store("/storage/mi/malek01/BSCModPep/theo_spec.dta", theo_spec);
          DTAFile().store("/storage/mi/malek01/BSCModPep/exp_spec.dta", exp[spectrum_id_matches[pd.reference].spec_index]);
          break;
        }
      }
      return EXECUTION_OK;
    }
};

int main(int argc, const char **argv)
{
  TOPPModPeptide tool;
  return tool.main(argc, argv);
}

// /buffer/ag_bsc/pmsb_workflows_2024/annotation/kili/BSCModPep/data 