# 10 – Dielektrikum und Polarisation

Kursstufe, Skript 1.12, S. 1-69–1-73.

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/10_dielektrikum_polarisation/simulation.html)

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/10_dielektrikum_polarisation/dielektrikum_polarisation.py)

## Untersuchungen

- Umschalter für Einschub parallel zu den Platten (Teilflächen) oder senkrecht zu den Platten (Teildicken) eines linearen, homogenen Dielektrikums mit Einfüllfaktor 0 bis 100 % (Regler und Zahleneingabe); relative Permittivität frei einstellbar.
- Vergleich der Fälle angeschlossene ideale Spannungsquelle (U konstant) und isolierter Kondensator (Q konstant).
- Veränderung von Plattenfläche, Plattenabstand und Ausgangsspannung, jeweils mit direkter Zahleneingabe.
- Vergleich von C, Q, U, E mit dem luftgefüllten Ausgangszustand; Anzeige von Ladungsänderung und Polarisation.
- Schematische Darstellung freier Plattenladungen, gebundener Oberflächenladungen und Dipole; Feldvektoren der freien Ladungen, Polarisation und resultierendes Feld mit einheitlichem Vektormaßstab.
- Diagramme der Modellfaktoren C/C₀, Q/Q₀ und U/U₀ = Ē/E₀ (mittlere Feldstärke); bei Reihenschichtung auch lokale Feldstärken E_Luft/E₀ und E_Mat/E₀; wahlweise in Abhängigkeit vom Einfüllfaktor oder der relativen Permittivität; identische Kurven werden zusammengefasst.

## Modellbedingungen

Der Luftzustand (Luft als Vakuum angenähert) ist die gemeinsame Referenz. Umschalten zwischen den Randbedingungen startet einen neuen Vergleich vom selben Luftzustand aus, **keinen zeitlichen Schaltvorgang**. Die geometrischen Parameter und Ausgangsspannung definieren neue Referenzzustände. Bei angeschlossener Quelle gilt U = U₀; beim isolierten Kondensator Q = Q₀.

- Parallel zu den Platten: Flächenanteil f (0 bis 1); C = C₀[(1−f)+εᵣ f]. Zwei parallel geschaltete Teilkondensatoren mit gleichem Abstand: E = U/d in beiden Bereichen; lokal σ_frei,Luft = ε₀ E und σ_frei,Mat = ε₀ εᵣ E.
- Senkrecht zu den Platten: Dickenanteil f; C = C₀/(1−f+f/εᵣ). Zwei elektrisch in Reihe geschaltete Schichten mit gleicher Fläche: σ_frei = Q/A überall gleich, E_Luft = σ_frei/ε₀ und E_Mat = E_Luft/εᵣ. Gesamtspannung U = d[(1−f)E_Luft+f E_Mat]. Mittlere Feldstärke Ē = U/d. Bei f=0 oder f=1 entfällt die jeweils fehlende Schicht; deren lokale Feldstärke wird nicht als Messwert angezeigt.

Der Polarisationsvektor im Material hat den Betrag P = ε₀(εᵣ − 1)E_Mat. Das Vektordiagramm zeigt bei f > 0 die lokale Feldüberlagerung im Material (E_frei = εᵣ E_Mat, E_Pol = −P/ε₀), bei f = 0 den Luftbereich. Die Partikel- und Ladungszeichen sind schematisch; freie Ladungszeichen sind zur Lesbarkeit nach außen versetzt. Pfeile im Kondensator zeigen die Feldrichtung, nicht die Stärke. Randfelder an Plattenrändern und an der Materialgrenze, Durchschlag und Sättigung werden nicht modelliert.

Materialwerte sind typische, gerundete Richtwerte und keine verbindlichen Materialdaten (abhängig von Frequenz, Temperatur und Zusammensetzung). Quellen für Beispiele: [Lessons In Electric Circuits, Kapitel 13](https://www-mdp.eng.cam.ac.uk/web/library/enginfo/textbooks_dvd_only/lessons_pdf/DC.pdf), [Physics of Classical Electromagnetism, Tabelle 2.1](https://library.uoh.edu.iq/admin/ebooks/89750-physics-of-classical-electromagnetism.pdf), [HyperPhysics](https://hyperphysics.phy-astr.gsu.edu/hbase/Tables/diel.html).

Python 3 mit NumPy, Matplotlib (inkl. Pillow) und Tkinter. Start: `python dielektrikum_polarisation.py`. Tests: `python dielektrikum_polarisation.py --test`.

Stand: Python und HTML verfügbar; 15 Python-Tests, 12 HTML-Modelltests, simulierte HTML-Bedienprüfung und 240 numerische Python/HTML-Vergleichsfälle mit beiden Diagrammachsen bestanden. Praktische Tests auf Desktop und im Browser stehen noch aus.
