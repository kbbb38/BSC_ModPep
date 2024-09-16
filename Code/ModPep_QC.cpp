#include <iostream>
#include <string>
#include <fstream>
#include <iomanip> 
#include <cmath>
#include <unordered_map>
#include <algorithm>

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
      registerInputFile_("tmp", "<file>", "", "Temporary file");
      setValidFormats_("tmp", { "idXML" } );
    }

    void correctRTFromMzML(std::vector<PeptideIdentification>& pep_IDs, const MSExperiment& exp)
    {
      std::unordered_map<String, double> rt_map;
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

    void createSpectraMap(std::vector<PeptideIdentification>& pep_IDs, std::unordered_map<double, PeptideIdentification*>& spectra_map)
    {
      if(pep_IDs.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide identifications are empty");
      }

      spectra_map.clear();
      for(auto &p : pep_IDs)
      {
        const double roundedRT = std::round(p.getRT() * 100000) / 100000.0; // Round RT
        if(spectra_map.find(roundedRT) == spectra_map.end()){
          spectra_map[roundedRT] = &p;
        }
        // else throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Multiple peptide identifications for RT " + String(roundedRT));
      }
    }

    void findIdentifiedSpectra(std::vector<pair<const MSSpectrum*, const PeptideIdentification*>>& identified_spectra, std::vector<const MSSpectrum*>& unidentified_spectra, std::unordered_map<double, PeptideIdentification*>& spectra_map, MSExperiment& exp)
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

      for(auto &e : exp)
      {
        const double roundedRT = std::round(e.getRT() * 100000) / 100000.0; // Round RT
        if(spectra_map.find(roundedRT) != spectra_map.end()) identified_spectra.push_back(make_pair(&e, spectra_map[roundedRT])); 
        else if (!e.empty()) unidentified_spectra.push_back(&e);
      }
    }  

    double calculateNumberOfPeaksSquared(const MSSpectrum& spec)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }
      return sqrt(spec.size());
    }

    double calculateArithmeticMean(const MSSpectrum& spec)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }
      double sum = 0;
      for (const auto& peak : spec)
      {
        sum += peak.getIntensity();
      }
      return sum / spec.size();
    }

    double calculateStdDevLoged(const MSSpectrum& spec, double mean)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      double sum = 0;
      for (const auto& peak : spec)
      {
        double diff = peak.getIntensity() - mean;
        sum += diff * diff;
      }
      return log(sqrt(sum / spec.size()));
    }

    double calculateSmallestMzRange(const MSSpectrum& spec, Int intensity_threshold = 95)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      if(!spec.isSorted())
      {
        throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is not sorted");
      }

      double total_intensity = 0.0;
      for (const auto& peak : spec)
      { 
        total_intensity += peak.getIntensity();
      }
      double target_intensity = total_intensity * (intensity_threshold / 100.0);

      double currentIntensity = 0.0;
      Size left = 0, right = 0;
      double smallestRange = std::numeric_limits<double>::max();

      while(right < spec.size())
      {
        currentIntensity += spec[right].getIntensity();
        while(currentIntensity > target_intensity)
        {
          double range = spec[right].getMZ() - spec[left].getMZ();
          if(range < smallestRange) smallestRange = range;
          currentIntensity -= spec[left].getIntensity();
          ++left;
        }
        ++right;
      }
      return smallestRange;
    }

    double totalIonCurrentPerMz(const MSSpectrum& spec, double smallest_range95)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      if(smallest_range95 == 0)
      {
        throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Smallest range is 0");
      }

      double totalIonCurrent = 0.0;
      for (const auto& peak : spec)
      {
        totalIonCurrent += peak.getIntensity();
      }
      return log(totalIonCurrent / smallest_range95);
    }

    double calculateStdDevGapsLoged(const MSSpectrum& spec)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      if(spec.size() < 2)
      {
        throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " has less than 2 peaks");
      }

      if(!spec.isSorted())
      {
        throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is not sorted");
      }

      std::vector<double> gaps;
      for (Size i = 1; i < spec.size(); ++i)
      {
        gaps.push_back(spec[i].getMZ() - spec[i-1].getMZ());
      }

      double mean = std::accumulate(gaps.begin(), gaps.end(), 0.0) / gaps.size();

      double sum = 0;
      for (const auto& gap : gaps)
      {
        double diff = gap - mean;
        sum += diff * diff;
      }
      return log(sqrt(sum / gaps.size()));
    }

    double calcultaNumOfNeighborAverage(const MSSpectrum& spec)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      if(!spec.isSorted())
      {
        throw OpenMS::Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is not sorted");
      }

      double count = 0;
      for (Size i = 0; i < spec.size(); ++i)
      {
        double mz = spec[i].getMZ();
        for (Size j = i + 1; j < spec.size(); ++j)
        {
          if (spec[j].getMZ() - mz > 2.0) break;
          ++count;
        }
        for (Int j = i - 1; j >= 0; --j)
        {
          if (mz - spec[j].getMZ() > 2.0) break;
          ++count;
        }
      }
      return count / spec.size();
    }

    double calculateSpectralEntropy(const MSSpectrum& spec)
    {
      if(spec.empty())
      {
        throw OpenMS::Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, spec.getNativeID() + " is empty");
      }

      double entropy = 0;
      double total_intensity = 0;
      for (const auto& peak : spec)
      {
        total_intensity += peak.getIntensity();
      }
      for (const auto& peak : spec)
      {
        double p = peak.getIntensity() / total_intensity;
        entropy += p * log(p);
      }
      return -entropy;
    }

    void calculateAndAddPredictors(SimpleSVM::PredictorMap& predictor_map, 
                               const MSSpectrum& spec, const String& prefix = "") 
    {
      double mean = calculateArithmeticMean(spec);
      predictor_map[prefix + "num_peaks"].push_back(calculateNumberOfPeaksSquared(spec));
      predictor_map[prefix + "log_mean"].push_back(log(mean));
      predictor_map[prefix + "std_dev"].push_back(calculateStdDevLoged(spec, mean));
      predictor_map[prefix + "smallest_range95"].push_back(calculateSmallestMzRange(spec, 95));
      predictor_map[prefix + "smallest_range50"].push_back(calculateSmallestMzRange(spec, 50));
      predictor_map[prefix + "total_ion_current"].push_back(totalIonCurrentPerMz(spec, predictor_map[prefix + "smallest_range95"].back()));
      predictor_map[prefix + "std_dev_gap"].push_back(calculateStdDevGapsLoged(spec));
      predictor_map[prefix + "num_neighbor_avg"].push_back(calcultaNumOfNeighborAverage(spec));
      predictor_map[prefix + "spectral_entropy"].push_back(calculateSpectralEntropy(spec));
    }

    void fillPredictorMap(SimpleSVM::PredictorMap& predictor_map, const MSSpectrum& spec) 
    { 
      // Original spectrum calculations
      calculateAndAddPredictors(predictor_map, spec, "original_");
      
      // High intensity calculations
      NLargest nl(5);
      MSSpectrum intensity_cutoff = spec;
      nl.filterSpectrumByWindow(intensity_cutoff, 100);
      calculateAndAddPredictors(predictor_map, intensity_cutoff, "intensity_cutoff_");
      
      // Deisotoped spectrum calculations
      MSSpectrum deisotope = spec;
      Deisotoper::deisotopeWithAveragineModel(deisotope, 0.1, false);
      calculateAndAddPredictors(predictor_map, deisotope, "deisotope_");  
    }
    
    struct ScalingParams {
    double mean;
    double std_dev;
    };
    
    double calculateMean(const std::vector<double>& values) {
      double sum = std::accumulate(values.begin(), values.end(), 0.0);
      return sum / values.size();
    }

    double calculateVariance(const std::vector<double>& values, double mean) {
      double sum = 0;
      for (const auto& value : values) {
        double diff = value - mean;
        sum += diff * diff;
      }
      return sum / values.size();
    }

    std::map<String, ScalingParams> calculateScalingParams(const SimpleSVM::PredictorMap& predictor_map) {
        std::map<String, ScalingParams> scaling_params;
        for (const auto& [key, values] : predictor_map) {
            double mean = calculateMean(values);
            double variance = calculateVariance(values, mean);
            double std_dev = std::sqrt(variance);
            scaling_params[key] = {mean, std_dev};
        }
        return scaling_params;
    }

    void scaleFeatures(SimpleSVM::PredictorMap& predictor_map, const std::map<String, ScalingParams>& scaling_params) {
        for (auto& [key, values] : predictor_map) {
            const auto& params = scaling_params.at(key);
            for (auto& value : values) {
                if (params.std_dev != 0) {
                    value = (value - params.mean) / params.std_dev;
                } else {
                    value = 0; // or another appropriate value for constant features
                }
            }
        }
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

      std::vector<ProteinIdentification> protein_ids;
      std::vector<PeptideIdentification> peptide_ids;
      IdXMLFile().load(ids, protein_ids, peptide_ids);

      cout << "Correcting RT..." << endl;
      correctRTFromMzML(peptide_ids, exp); //temp: Correct RT in peptide IDs using MzML file

      cout << "Pairing peptide IDs with spectra..." << endl;
      std::unordered_map<double, PeptideIdentification*> rt_spectra_map; 
      createSpectraMap(peptide_ids, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment

      std::vector<pair<const MSSpectrum*, const PeptideIdentification*>> spectra_identification_pairs_masked;
      std::vector<const MSSpectrum*> unidentified_spectra;
      findIdentifiedSpectra(spectra_identification_pairs_masked, unidentified_spectra, rt_spectra_map, exp); //Find identified and unidentified spectra using spectra_map
      std::sort(spectra_identification_pairs_masked.begin(), spectra_identification_pairs_masked.end(), [](const auto& lhs, const auto& rhs) { return lhs.second->getHits()[0].getScore() < rhs.second->getHits()[0].getScore(); });

      cout << "Generating training data..." << endl;
      SimpleSVM::PredictorMap predictors;
      std::map<Size, double> outcomes;
      std::vector<Size> index;

      // Size index_tmp = 0;
      // for(Size i = 0; i < unidentified_spectra.size() && i < 1000; ++i)
      // {
      //   fillPredictorMap(predictors, *unidentified_spectra[i]);
      //   outcomes[i] = 0;
      //   ++index_tmp;
      // }

      for(Size i = 0; i < spectra_identification_pairs_masked.size(); ++i) 
      {
        fillPredictorMap(predictors, *spectra_identification_pairs_masked[i].first);
        if(i < 1000) outcomes[i] = 1;
        else if(i > spectra_identification_pairs_masked.size() - 1001) outcomes[i] = 0;
        else index.push_back(i);
      }

      // cout << "Calculating scaling parameters..." << endl;
      // auto scaling_params = calculateScalingParams(predictors);

      // cout << "Scaling training features..." << endl;
      // scaleFeatures(predictors, scaling_params);
      
      cout << "Training SVM..." << endl;
      SimpleSVM svm;
      
      auto param = svm.getParameters();
      param.setValue("kernel", "linear");
      svm.setParameters(param);

      cout << "Predicting..." << endl;
      svm.setup(predictors, outcomes, true);
      std::vector<SimpleSVM::Prediction> predictions;
      svm.predict(predictions, index);
      
      // -----------------------------------------------------------------------

      cout << "Loading run with PTMs..." << endl;
      String tmp = getStringOption_("tmp");
      std::vector<PeptideIdentification> peptide_ids_new;
      IdXMLFile().load(tmp, protein_ids, peptide_ids_new);
      
      correctRTFromMzML(peptide_ids_new, exp); //temp: Correct RT in peptide IDs using MzML file
      createSpectraMap(peptide_ids_new, rt_spectra_map); //Create a Map of RT to PeptideIdentification for faster assignment

      std::vector<pair<const MSSpectrum*, const PeptideIdentification*>> spectra_identification_pairs;
      findIdentifiedSpectra(spectra_identification_pairs, unidentified_spectra, rt_spectra_map, exp); //Find identified and unidentified spectra using spectra_map

      ofstream scores("/storage/mi/malek01/BSCModPep/scores.txt");

      cout << "Comparing scores..." << endl; 
      for (Size i = 0; i < predictions.size(); ++i)
      {
        double svm_score = predictions[i].probabilities[1.0];
        for(auto &j : spectra_identification_pairs)
        {
          if(*j.first == *spectra_identification_pairs_masked[index[i]].first) 
          {
            double id_score = spectra_identification_pairs_masked[index[i]].second->getHits()[0].getScore();
            if(j.second->getHits()[0].getSequence() != spectra_identification_pairs_masked[index[i]].second->getHits()[0].getSequence())
            {
              scores << svm_score << " " << id_score << " " << 1 << "\n";
            }
            else
            {
              scores << svm_score << " " << id_score << " " << 0 << "\n";
            }
            break;
          }
        }
      }
      
      // for (auto &i : spectra_identification_pairs_masked)
      // {
      //   for(auto &j : spectra_identification_pairs)
      //   {
      //     if(*i.first == *j.first)
      //     {
      //       scores << i.second->getHits()[0].getScore() << " " << j.second->getHits()[0].getScore() << "\n";
      //     }
      //   }
      // }


      return EXECUTION_OK;
    }

};

int main(int argc, const char **argv)
{
  TOPPModPeptide tool;
  return tool.main(argc, argv);
}