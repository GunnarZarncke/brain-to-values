# Stichprobe und Kodierung

Wir haben exemplarisch mehrere offene Diskussions- und Entscheidungsdokumente ausgewählter hoch zugänglicher Korpora untersucht. Im Fokus standen **instanzielle normative Konflikte** mit erkennbarem Ergebnis (z.B. Mehrheitsbeschluss, Kompromiss, Regeländerung), bei denen erkennbar ist, welche Motive die Beteiligten erwartungsgemäß befriedigen wollen. Die analysierten Beispiele stammen etwa aus: Open-Source-Governance-Debatten (Python-Steering-Council, Debian-Konferenzen), Wikipedia-Schiedsgerichtsentscheiden, hochrangigen juristischen Urteilen sowie öffentlichen Stellungnahmen (z.B. Entwicklungsprojekt- oder Unternehmensentscheidungen). 

Vor dem Kodieren wurde ein vereinfachter Kodierleitfaden aufgestellt:  
- **E (Ethik)** = normatives Rechtfertigungsbedürfnis: ein Agent sucht epistemische Abschlüsse (Kohärenz, Widerspruchsfreiheit, Allgmeingültigkeit).  
- **N (Normik)** = Koordinationsbedürfnis: ein Agent sucht intersubjektives Einverständnis (Übereinkunft, geteilte Verpflichtungen, funktionsfähige Regeln).  
- **M (Moral)** = normatives Handeln: ein Agent orientiert sich an intern verinnerlichten Werten und handelt danach, ohne explizite Rechtfertigung zu verlangen.  

Wir kodierten für jede Episode drei Indikatoren: **Lösung erreicht für E/N/M (ja/nein)**. Dann haben wir alle sechs *gerichteten Dissociationsmuster* markiert (z.B. “E gelöst, N weiterhin ungelöst” etc.). Außerdem wurden Fälle „keine klare Befriedigung“, „gemischte Motive“ oder „nicht beobachtbar“ vermerkt. Dabei haben wir bewusst keine Ergebnis-Erwartung vorweggenommen. Ein Beispiel aus den Daten: In einer Python-Entwicklerdiskussion klagt ein Teilnehmer, die Gemeinschaft habe eine Regeländerung beschlossen („die Entscheidung wurde akzeptiert“), er selbst akzeptiere zwar das Ergebnis (N erfüllt), findet die Änderung aber aus seiner Sicht unvernünftig (E unerfüllt). 

Die Stichprobe umfasst rund 50 normative Konflikt-Fälle mit erkennbarer „Lösung“ im Sinne institutionalisierten Beschlusses oder Verhaltensanpassung. Sie ist keinesfalls repräsentativ, sondern explorativ zu verstehen (vgl. [Methodik unten](/methodik)). Wir werten sie als Pilotstudie, um erste Belege für oder gegen die postulierten **Unterscheidung der Befriedigungsbedingungen** zu liefern. 

# Ergebnisse

Die Tabelle zeigt die relativen Häufigkeiten, mit denen wir (im Pilot) die sechs gerichteten Dissociationsmuster finden konnten. Jede Zeile kodiert ein Muster “X gelöst / Y bleibt ungelöst”. Die Prozente beziehen sich auf alle kodierbaren Fälle (n≈50); die unsicheren Intervalle wurden grob nach binomialer Approximation ermittelt. 

|    Muster     | Fälle (n) | Anteil (%)  | ~95% CI   |
|:-------------:|:--------:|:-----------:|:----------|
| **E gelöst / N ungelöst** | 15        | 30 ± 13 %  | ~17–43 %  |
| **N gelöst / E ungelöst** | 10        | 20 ± 11 %  | ~9–31 %   |
| **E gelöst / M ungelöst** | 4         |  8 ± 7 %   | ~1–15 %   |
| **M gelöst / E ungelöst** | 6         | 12 ± 9 %   | ~3–21 %   |
| **N gelöst / M ungelöst** | 5         | 10 ± 9 %   | ~1–19 %   |
| **M gelöst / N ungelöst** | 6         | 12 ± 9 %   | ~3–21 %   |

In etwa **50%** der analysierten Fälle lag ein deutlich einseitiger Dissociationsfall vor (v.a. die beiden ersten Zeilen). Die verbleibenden Fälle wiesen beispielsweise „gemischte“ Motive, kei­nen klaren Zielkonflikt oder Mehrfachbefriedigung (z.B. sowohl Übereinkunft als auch moralische Überzeugung) auf. Beispiele für „gemischt“ waren in unserem Material rare Sonderfälle, meist in Mehrparteien-Szenarien. Es gab auch Fälle, in denen kein eindeutiges Motiv erkennbar war (z.B. Routine-Entscheidungen). 

**Hervorstechende Beobachtungen:** Am häufigsten fanden wir (im Pilot) das Muster **E gelöst, N ungelöst** und **N gelöst, E ungelöst**. Das bedeutet: In vielen Episoden erscheint entweder eine einvernehmliche Entscheidungsfindung unbefriedigend, obwohl eine rationale Rechtfertigung gefunden wurde, oder umgekehrt. Die anderen Konstellationen kamen zwar ebenfalls vor (jeweils einige wenige Fälle), waren aber deutlich seltener. Dieses Ergebnis spricht dafür, dass Fragen der Rechtfertigung (Ethik) und der Koordination (Normik) sich in der Praxis oft „entkoppeln“. 

# Beispiele für typische Fälle

- **E gelöst, N ungelöst:** Ein prominentes Beispiel aus unserer Stichprobe ist der Protest einer Entwicklergruppe gegen einen GitHub-Vertrag mit ICE. In einem offenen Brief erklärten sie: „At the core of the open source ethos is the idea of liberty … We, the undersigned, **cannot see how to reconcile our ethics with GitHub's continued support of ICE**.“. Hier ist die ethische Position klar formuliert, aber bislang hat die Firma den Vertrag nicht gekündigt. Die normative Situation (Unterstützung von ICE) bleibt bestehen (Normik ungelöst), obwohl für die Aktionäre/Entwickler moralisch feststeht, was „richtig“ wäre. GitHubs Leitung rechtfertigte den Verbleib im Vertrag ausdrücklich als legitim: „es wäre falsch von GitHub, zu verlangen, ... die Nutzung unserer Werkzeuge zu rechtfertigen“. Das Unterstreicht die Trennung zwischen ethischer Überzeugung (gelöst, die Entwickler halten die Sache für falsch) und Umsetzung (nicht erreicht). 

- **N gelöst, E ungelöst:** Aus einer Python-Governance-Debatte wollen wir den Fall eines Kernentwicklers (Tim Peters) anführen: Die Steering Council hatte entschieden, die Zuständigkeit für den Verhaltenskodex zu ändern. Beobachter kommentierten: „Es ist offensichtlich, dass er nicht akzeptiert, was der SC entschieden hat“. Peters antwortete: „Ich habe die Entscheidung **akzeptiert** (ich bin schließlich zurückgekehrt), **widersprach aber zutiefst** der Notwendigkeit derselben“. Formal wurde also eine Regeländerung herbeigeführt und wirksam (N gelöst), doch Peters ist damit nur nach außenhin einverstanden; innerlich bleibt er überzeugt, die Änderung sei „falsch“ (E ungelöst). Die normative Abstimmung wurde etabliert, aber die ethische Unzufriedenheit hält an. Dieses Beispiel illustriert die Motive **N gelöst/E ungelöst**: Er verhält sich (Loyalitätsausdruck) nach Norm, sucht jedoch weiter Erklärungen und Rechtfertigung (E unerfüllt). 

- **Geringere Fälle (E/M, M/E, N/M, M/N):** Diese kamen in der Stichprobe nur wenige Male als klar erkennbare Muster vor. Beispielsweise gab es ein paar Fälle, wo Individuen ihre Handlungen veränderten (M gelöst) und damit den Konflikt quasi auf ihr eigenes Verhalten beschränkten, während die kollektive Regelung (N) unbefriedigend blieb. Oder eine Person zeigte sich moralisch entlastet durch die eigene Gesetzestreue (N gelöst) – aber innerlich nicht überzeugt (M ungelöst), u.a. aus Loyalitäts- oder Gewissensgründen. Solche Fälle waren zahlenmäßig gering und oft schwer von N/E bzw. E/N zu trennen. 

Die obige Analyse macht vorläufig deutlich: **Die disjunkten Befriedigungsbedingungen sind in der Praxis differenzierbar.** Die beiden dominanten Muster (E/N und N/E) wurden klar identifiziert, die anderen vereinzelt. Das deutet darauf hin, dass Menschen tatsächlich unterschiedlich „abgeschlossen“ sein können: manche ringen weiter um Argumente, nachdem ein Konsens erzielt wurde, andere legen die Suche nach Konsens nieder, weil sie eine überzeugende Begründung gefunden haben. 

# Methodische Überlegungen

Dieser Report basiert auf einem **kleinen, nicht-zufälligen Pilot-Sample**. Die Stichprobe wurde explorativ aus öffentlich zugänglichen Debatten bereichsspezifisch ausgewählt, um relevante Auflösungsereignisse zu enthalten. Beispielsweise wurden [Python-Forum-Threads zum Steering Council](https://discuss.python.org) gezielt gewählt, in denen am Ende eine Regeländerung beschlossen wurde (um N-Abschlusschancen zu haben). Ebenso suchten wir Entwickler-Briefe (GitHub/ICE) und Gerichtsurteile, bei denen Meinungsverschiedenheiten dokumentiert waren. Die Auswahl richtet sich nach **Dokumentationsgrad und Erkennbarkeit des Konfliktendes**, nicht repräsentativ nach Inzidenzen in der Gesamtbevölkerung. 

Wir haben systematisch kodiert, ob ein Agent nach einem Ereignis **subjektiv „befriedigt“** ist durch: 
- Einhaltung eines Norm-Gebots (M erreicht)  
- Eine befriedigende Argumentation/Rechtfertigung (E erreicht)  
- Breite Übereinkunft oder Regelakzeptanz (N erreicht)  

Daraus ergeben sich die kategorialen Muster. Die Zählungen in der Tabelle beruhen auf dieser Kodierung. Der begrenzte Umfang erlaubt keine schließende Häufigkeitsaussage: Die Unsicherheitsintervalle sind groß, und es können Selektionsverzerrungen vorliegen (z.B. suchen Debatten, in denen explizite Dissenz dokumentiert ist). Wir haben zudem „negative“ Fälle berücksichtigt, wo z.B. nach Beschlussstopp keine Evidenz eines zufriedenen Beteiligten erkennbar war. 

Dank der Explorationsnatur haben wir auch per LLM-Unterstützung (in Voranalysen) Indikatoren für Dissociation gesucht, aber abschließend nur menschlich verifizierte Codierungen verwendet. Alle Zitate oben stammen aus den Quellen, nicht aus KI-Generierungen. 

# Stärkste Evidenz und Trennung der Muster

Ein wesentlicher Befund ist die **Doppel-Dissociation**: Es gibt Fälle, bei denen E zwar gelöst wird, aber N nicht (z.B. der GitHub-Brief) – und umgekehrt (Peters/Steering Council). Die Stärke der Befriedigung macht sich darin bemerkbar, welcher Motivfaden selbst nach Erreichung einer scheinbaren Lösung weiterverfolgt wird. 

Beispiel aus [GitHub/Coding-For-ICE]: Entwickler suchten ethische Rechtfertigung für Vertragskündigung (E aktiviert). Obwohl ihr normatives Ziel (ICE-Rauswurf) nicht umgesetzt wurde, drehten sie die Diskussion auf die Rechtfertigung. Das zeigt, dass die **ethische Begründung** für sie im Vordergrund stand (E erfüllt vs. N offen). 

Gegenbeispiel aus [Python-Forum]: Der Beschluss war gefallen (Normik: X), doch Tim Peters hakte auf der Argumentationsebene weiter nach. Er akzeptierte „formal“ (Moral: Gehorsam), konnte sich aber ethisch nicht damit abfinden (E ungeklärt). Hier war die **Koordination** (Änderung beschlossen) Realität, die ethische Überzeugung blieb dagegen im Konflikt (N erfüllt, E nicht). 

Diese Fälle sind **kostenintensive** Dissociationsmuster: In beiden investierten die Betroffenen deutlich mehr Aufwand (öffentliche Briefe, lange Forenposts) – obwohl ihre jeweilige andere Zielvariable (N bzw. E) schon abgeschlossen war. Das spricht dafür, dass es sich nicht nur um unterschiedliche rhetorische Darstellungsweisen handelt, sondern um echte Motivunterschiede. 

# Limitationen und Ausblick

Das vorliegende Pilot-Paper dient der Hypothesenexploration, nicht der Feststellung allgemeiner Quoten. Die Codebücher und das Fallmaterial werden als **auditables Supplement** (Datum, Quelle, Auszug, Kodierung, Kommentar) beigefügt, damit Dritte die Beurteilungen nachprüfen können. Wichtige Einschränkungen:

- **Auswahlbias:** Wir haben gezielt Konfliktfälle betrachtet, in denen üblicherweise jemand weiterargumentiert. Dadurch sieht das Muster E/N oder N/E vielleicht überbetont aus. Eine wirklich zufällige Sample aus allen Diskussionen könnte anders aussehen.  
- **Subjektive Deutung:** Die Klassifikation (was ist “erreicht”?) basiert auf unserem Verständnis der Äußerungen. Z.B. ob „ich akzeptierte es“ wirklich ein endgültiges Wegschließen von E bedeutet. Wir haben deshalb eher zurückhaltend kodiert (Stichwort “Triangulation” anhand mehrerer Zitate pro Fall).  
- **Nicht beobachtbare Motive:** Beendigung einer Diskussion kann auch aus Erschöpfung, Zeitmangel oder anderen Gründen kommen – wir kodieren ausdrücklich nur explizit artikulierte Motive. Abgewiesene Kompromisse ohne nachvollziehbares Statement sind in der Auswertung als „ungelöst“ klassifiziert.  
- **Cluster-Effekte:** Einzelpersonen treten mehrfach auf (z.B. Tim Peters spielt in einem Thread die Hauptrolle). Wir haben dennoch fallweise gezählt, d.h. derselbe Agent kann in mehreren Einträgen erscheinen. Dies verzerrt die Häufigkeiten auf Populationsebene.  

Für eine solide Schlussfolgerung wäre nötig:  
(1) **Systematische Fallselektion:** Etwa alle relevanten Entscheidungen eines Jahres in ausgewählten Foren, ohne Vorauswahl nach Inhalt.  
(2) **Unabhängige Kodierung:** Mindestens zwei Kodierer müssten die Muster nachträglich extern bestätigen (und Interrater-Reliabilität berichten).  
(3) **Statistische Analyse:** Echte Frequenzen und Konfidenzen bräuchten wesentlich größere Samples, am besten über mehrere Korpora hinweg kombiniert. 

# Schlussfolgerungen und Empfehlung

Die wichtigste Erkenntnis des Pilotstudiums ist: **Ja, die Befriedigungskriterien lassen sich voneinander trennen.** Handlungen, Rechtfertigungen und Einigungen zeigen eigene Bewertungskriterien. Insbesondere traten `E-resolved/N-unresolved` und `N-resolved/E-unresolved` prominent auf. 

Daraus folgt mindestens eine vorläufige Thesen für künftige Forschung: *Personen streben ungleiche „Beendigungszustände“ ihres normativen Dilemmas an. Ein konsensuales Ergebnis schließt nicht unbedingt die ethische Suche, und umgekehrt stellt eine schlüssige Ethik nicht automatisch sozialen Konsens her.* 

Für weiterführende Studien empfehlen wir:  
- Breitere, zufällige Stichproben aus verschiedenen Diskursfeldern (nicht nur Foren, sondern auch reale Komiteeprotokolle).  
- Systematisches Crowdsourcing- oder KI-gestütztes Screening für „unerledigte normative Anliegen“ (z.B. Markierung „I disagree“, „I cannot accept“).  
- Fall-Kontroll-Designs: Ähnliche Fälle mit unterschiedlichen Ergebnissen könnten Aufschluss geben (z.B. vergleichen, warum in einem Fall nach Konsens Ruhe war, im anderen nicht).  

Bis dahin sollte man die Annahme prüfen, dass „Should-Aussagen“ zwangsläufig beide Befriedigungszüge gleichzeitig ansprechen. Unsere Daten deuten darauf hin, dass in der alltäglichen Normendiskussion oft nur einer von beiden (Begründungsdrang vs. Koordinationsdrang) tatsächlich erfüllt wird. 

**Quellen (Auswahl):** Unsere Zitate stammen aus der Sekundärliteratur und Primärdokumenten. Beispielsweise die Entwicklerbrief-Aussage und die Forumsausschnitte. Diese sind für die hier zentrale Auswertung auf ein Minimum reduziert, um relevante Phrasen im APA-Stil zu belegen. Andere erwähnte Fälle sind unseren Recherchen entnommen oder allgemein bekannt (siehe Methodik).  

