# Code und Daten
Code und zusätzliche Dateien zur Bachelorarbeit **"Post-Identifikationsstrategien zur Detektion von Peptidmodifikationen: Implementierung und Analyse"**

## Code
Um die einzelnen Implementierungen in OpenMS verwenden zu können, muss die jeweilige Datei in den Ordner `OpenMS/src/topp` hinzugefügt werden. Zudem muss die Datei `executables.cmake` um den Namen der jeweiligen Datei ergänzt werden.

### Ansätze

- **Ansatz 1: Abhängige Peptidsuche ∆M:** `ModPep_DP`
- **Ansatz 1: Abhängige Peptidsuche ∆RT:** `ModPep_RT` (R-Script `RTdelta`)
- **Ansatz 2: Dynamische Qualitätskontrolle:** `ModPep_QC` (R-Scripts `SVMScore_and_IDScores`, `SVM_crossvalidation`)
- **Ansatz 3: Kombination mit de-Novo-Tool:** `ModPep_DN` (R-Scripts `FRDScoren_and_Metrik`, `replace_charge_mzTab`)
- **Ansatz 4: Sequence-Tags:** `ModPep_ST` (R-Script `FRDScoren_and_Metrik`)

### R-Scripts
Die R-Scripts `RTdelta`, `SVMScore_and_IDScores`, `FRDScoren_and_Metrik` funktionieren mit der derzeitigen Ausgabe der einzelnen Ansätze. Das R-Script `SVM_crossvalidation` wurde für eine frühere Version des Codes erstellt und der passende Ausgabetyp müsste dementsprechend neu implemntiert werden. Das R-Script `replace_charge_mzTab` funktioniert auf eine durch CasaNovo erstellte mzTab-Datei.

## Dependent Peptide Search
Ergebnisse der MSFragger Open-Search und der abhängigen Peptidsuche.

## QualityControl
Die Testdaten, die zur Überprüfung der Implementierung verwendet wurden.

## DeNovo
Die Testdaten, die zur Überprüfung der Implementierung verwendet wurden. Zwei zusammengehörige .dta-Dateine beinhalten die Informationen über die Spektren. In der dazugehörigen .txt-Datei ist Informationen über die vorhergesagten Sequenzen, sowie Coverage und FDR-Score zu finden.
