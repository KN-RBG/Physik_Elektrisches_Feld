# 17 – Laden und Entladen eines Kondensators

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/17_kondensator_rc/kondensator_rc.py)

## Untersuchung

- Idealer RC-Kreis: Laden mit konstanter Quellenspannung aus ungeladenem Zustand; Entladen aus vollständig geladenem Zustand bei abgetrennter Quelle.
- Spannung, Widerstand und Kapazität per Schieberegler bzw. direkter Eingabe veränderbar. Zeitmarke in Diagrammen verschiebbar; Animation mit wählbarem Zeitraffer (1×: eine Zeitkonstante pro realer Sekunde), Pause und Reset.
- Drei Auswertungen: Zeitverläufe von U_C, I und Q; grafische und rechnerische Kapazitätsbestimmung über Halbwertszeit bzw. Zeitkonstante (theoretische Lösung ein-/ausblendbar); Leistung und Energie in Kondensator, Widerstand und Quelle.
- Stromreferenz positiv im Uhrzeigersinn (beim Laden zur oberen Platte); negativer Strom beim Entladen. Widerstandsleistung stets positiv. Die Fläche unter P_R(t) bis zur Zeitmarke entspricht W_R.
- Ideale Bauteile; keine Messdatenabweichung. Die Zeitachse reicht jeweils bis 6τ und passt sich an R und C an. Beim Ändern von R oder C bleibt t/τ konstant. Moduswechsel beginnt beim jeweiligen Anfangszustand mit t=0.

## Start

Python 3 mit tkinter, numpy, matplotlib und Pillow. Start mit `python kondensator_rc.py`, Selbsttest mit `python kondensator_rc.py --test`.

8 automatisierte Testgruppen einschließlich 400 zufälliger Parameterfälle jeweils für Laden und Entladen, Energie- und Leistungsbilanz, Ableitung, Integral, Grenzwerte und Grafikrendering bestanden. Windows-Praxistest und HTML-Version folgen.
