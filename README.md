# Code und Daten
Code und zusätzliche Dateien zur Bachelorarbeit **"Post-Identifikationsstrategien zur Detektion von Peptidmodifikationen: Implementierung und Analyse"**

## Code
Um die einzelnen Implementierungen in OpenMS verwenden zu können, muss die jeweilige Datei in den Ordner `OpenMS/src/topp` hinzugefügt werden. Zudem muss die Datei `executables.cmake` um den Namen der jeweiligen Datei ergänzt werden.

### Ansätze

- **Ansatz 1: Abhängige Peptidsuche ∆M:** `ModPep_DP`
- **Ansatz 2: Abhängige Peptidsuche ∆RT:** `ModPep_RT`
- **Ansatz 3: Dynamische Qualitätskontrolle:** `ModPep_QC`
- **Ansatz 4: Kombination mit de-Novo-Tool:** `ModPep_DN`
- **Ansatz 5: Sequence-Tags:** `ModPep_SQ`

## Dependent Peptide Search
Ergebnisse der MSFragger Open-Search und der abhängigen Peptidsuche.

## QualityControl
Die Testdaten, die zur Überprüfung der Implementierung verwendet wurden.

## DeNovo
Die Testdaten, die zur Überprüfung der Implementierung verwendet wurden. Zwei zusammengehörige .dta-Dateine beinhalten die Informationen über die Spektren. In der dazugehörigen .txt-Datei ist Informationen über die vorhergesagten Sequenzen, sowie Coverage und FDR-Score zu finden.
