# 10 – Dielektrikum und Polarisation

Kursstufe, Skript 1.12, S. 1-69–1-73.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/10_dielektrikum_polarisation/dielektrikum_polarisation.py)

## Untersuchungen

- Vollständiges Einsetzen und Entfernen eines linearen, homogenen Dielektrikums bei frei einstellbarer relativer Permittivität.
- Vergleich der Fälle angeschlossene ideale Spannungsquelle (U konstant) und isolierter Kondensator (Q konstant).
- Veränderung von Plattenfläche, Plattenabstand und Ausgangsspannung, jeweils mit direkter Zahleneingabe.
- Vergleich von C, Q, U, E mit dem luftgefüllten Ausgangszustand; Anzeige von Ladungsänderung und Polarisation.
- Schematische Darstellung freier Plattenladungen, gebundener Oberflächenladungen und Dipole; Feldvektoren der freien Ladungen, Polarisation und resultierendes Feld mit einheitlichem Vektormaßstab.
- Diagramme der Modellfaktoren C/C₀, Q/Q₀ und U/U₀ = E/E₀; identische Kurven werden zusammengefasst.

## Modellbedingungen

Der Luftzustand (Luft als Vakuum angenähert) ist die gemeinsame Referenz. Umschalten zwischen den Randbedingungen startet einen neuen Vergleich vom selben Luftzustand aus, **keinen zeitlichen Schaltvorgang**. Die geometrischen Parameter und Ausgangsspannung definieren neue Referenzzustände. Beim Einsetzen gilt C = εᵣ C₀. Bei angeschlossener Quelle gilt U = U₀; beim isolierten Kondensator Q = Q₀. Die freie Oberflächenladungsdichte ist Q/A, die Polarisationsdichte P = ε₀(εᵣ − 1)E. E_frei = Q/(ε₀ A), E_Pol = −P/ε₀. Die Partikel- und Ladungszeichen sind schematisch; freie Ladungszeichen sind zur Lesbarkeit nach außen versetzt. Randfelder, Durchschlag, Sättigung und teilweise eingeführte Dielektrika werden nicht modelliert.

Materialwerte sind typische, gerundete Richtwerte und keine verbindlichen Materialdaten (abhängig von Frequenz, Temperatur und Zusammensetzung). Quellen für Beispiele: [Lessons In Electric Circuits, Kapitel 13](https://www-mdp.eng.cam.ac.uk/web/library/enginfo/textbooks_dvd_only/lessons_pdf/DC.pdf), [Physics of Classical Electromagnetism, Tabelle 2.1](https://library.uoh.edu.iq/admin/ebooks/89750-physics-of-classical-electromagnetism.pdf), [HyperPhysics](https://hyperphysics.phy-astr.gsu.edu/hbase/Tables/diel.html).

Python 3 mit NumPy, Matplotlib (inkl. Pillow) und Tkinter. Start: `python dielektrikum_polarisation.py`. Tests: `python dielektrikum_polarisation.py --test`.

Stand: Python implementiert, elf Modell-, Eingabe- und Grafiktests bestanden; interaktiver Desktop-Praxistest und HTML offen. Portalaufnahme nach HTML-Fertigstellung.
