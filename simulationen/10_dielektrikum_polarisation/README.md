# 10 – Dielektrikum und Polarisation

Kursstufe, Skript 1.12, S. 1-69–1-73.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/10_dielektrikum_polarisation/dielektrikum_polarisation.py)

## Untersuchungen

- Seitliches Einschieben eines linearen, homogenen Dielektrikums mit Einfüllfaktor 0 bis 100 % (Regler und Zahleneingabe); relative Permittivität frei einstellbar.
- Vergleich der Fälle angeschlossene ideale Spannungsquelle (U konstant) und isolierter Kondensator (Q konstant).
- Veränderung von Plattenfläche, Plattenabstand und Ausgangsspannung, jeweils mit direkter Zahleneingabe.
- Vergleich von C, Q, U, E mit dem luftgefüllten Ausgangszustand; Anzeige von Ladungsänderung und Polarisation.
- Schematische Darstellung freier Plattenladungen, gebundener Oberflächenladungen und Dipole; Feldvektoren der freien Ladungen, Polarisation und resultierendes Feld mit einheitlichem Vektormaßstab.
- Diagramme der Modellfaktoren C/C₀, Q/Q₀ und U/U₀ = E/E₀; wahlweise in Abhängigkeit vom Einfüllfaktor oder der relativen Permittivität; identische Kurven werden zusammengefasst.

## Modellbedingungen

Der Luftzustand (Luft als Vakuum angenähert) ist die gemeinsame Referenz. Umschalten zwischen den Randbedingungen startet einen neuen Vergleich vom selben Luftzustand aus, **keinen zeitlichen Schaltvorgang**. Die geometrischen Parameter und Ausgangsspannung definieren neue Referenzzustände. Bei seitlicher Teilfüllung mit Flächenanteil f (0 bis 1) gilt C = C₀[(1−f)+εᵣ f]. Das entspricht zwei parallel geschalteten Teilkondensatoren, deren Plattenabstand gleich ist. Bei angeschlossener Quelle gilt U = U₀; beim isolierten Kondensator Q = Q₀. Q/A ist die über die gesamte Platte gemittelte freie Oberflächenladungsdichte. Lokal gilt im Luftbereich σ_frei = ε₀ E und im Materialbereich σ_frei = ε₀ εᵣ E; beide Bereiche haben dieselbe resultierende Feldstärke E = U/d. Der Polarisationsvektor im Material hat den Betrag P = ε₀(εᵣ − 1)E. Das Vektordiagramm zeigt bei f > 0 die lokale Feldüberlagerung im Material (E_frei = εᵣ E, E_Pol = −P/ε₀), bei f = 0 den Luftbereich. Die Partikel- und Ladungszeichen sind schematisch; freie Ladungszeichen sind zur Lesbarkeit nach außen versetzt. Randfelder an Plattenrändern und an der Materialgrenze, Durchschlag, Sättigung sowie Teilfüllung in Feldrichtung werden nicht modelliert.

Materialwerte sind typische, gerundete Richtwerte und keine verbindlichen Materialdaten (abhängig von Frequenz, Temperatur und Zusammensetzung). Quellen für Beispiele: [Lessons In Electric Circuits, Kapitel 13](https://www-mdp.eng.cam.ac.uk/web/library/enginfo/textbooks_dvd_only/lessons_pdf/DC.pdf), [Physics of Classical Electromagnetism, Tabelle 2.1](https://library.uoh.edu.iq/admin/ebooks/89750-physics-of-classical-electromagnetism.pdf), [HyperPhysics](https://hyperphysics.phy-astr.gsu.edu/hbase/Tables/diel.html).

Python 3 mit NumPy, Matplotlib (inkl. Pillow) und Tkinter. Start: `python dielektrikum_polarisation.py`. Tests: `python dielektrikum_polarisation.py --test`.

Stand: Python implementiert, 13 Modell-, Eingabe- und Grafiktests bestanden; interaktiver Desktop-Praxistest und HTML offen. Portalaufnahme nach HTML-Fertigstellung.
