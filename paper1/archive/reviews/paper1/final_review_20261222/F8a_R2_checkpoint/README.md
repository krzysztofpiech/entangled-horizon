# F8a R2 — poprawki po audycie R1

**Decyzja — rekomenduję pełny replay R2 na sprawdzonej konfiguracji Linux x86-64 po pomyślnych testach wstępnych na maszynie docelowej.** Trzy wykazane usterki zostały usunięte. Pełnego przebiegu nie uruchamiałem. Globalne minimum R2, pełne pokrycie i liczba nierozstrzygniętych komórek pozostają nieznane.

[Certyfikator C++](certify_qh_slab_r2.cpp) · [Weryfikator śladu](verify_topology.py) · [Testy](tests) · [Logi](logs) · [Manifest](SHA256SUMS)

**Wznowienie po przerwaniu** obsługuje [replay.py](replay.py). Przed uruchomieniem zobacz [instrukcję, testy i ograniczenia](CHECKPOINTS.md). Nowe [logi](checkpoint_logs) dotyczą wersji z zapisem postępów. Katalog [logs](logs) zachowuje oryginalne wyniki sprzed rozszerzenia.

R2 zachowuje geometrię podziałów, arytmetykę etapów 1 i 3, drabiny odcięć, kryterium akceptacji i 24 końce wejściowe R1. Dolna granica musi być ściśle większa od `0x1.ccf6be37de93bp-3`, czyli od liczby binary64 nieco większej od dokładnego $0{,}22508$. Zmiany dotyczą sprawdzania środowiska, perturbacji BBP w etapie 2, raportowania awarii i kontraktu pliku liści. R1 i wyniki wcześniejszych prac pozostają w osobnych katalogach.

## 1. Trzy poprawki i próby obalenia

### Środowisko zmiennoprzecinkowe

[Kontrola w C++](certify_qh_slab_r2.cpp#L80) łączy `fegetround()` z bezpośrednim odczytem MXCSR na x86, sprawdzeniem remisów i wartości po obu stronach zera oraz testami stopniowego niedomiaru. Maska `0x6000` sprawdza tryb zaokrąglania, a `0x8040` bity FTZ/DAZ. Flagi wyjątków pozostają poza maską. Program odrzuca złą konfigurację bez przełączania trybu za użytkownika. Sprawdza wątek główny przed startem oraz każdy wątek OpenMP na wejściu, przed każdym korzeniem i po zakończeniu pętli. Błąd blokuje status COMPLETE i końcowy PASS.

[Odtworzenie R1](logs/baseline.log) i [wynik R2](logs/probes.log) pokazują różnicę po przestawieniu wyłącznie MXCSR. R1 dopuścił zaokrąglanie w górę, w dół i do zera. R2 odrzucił wszystkie trzy oraz cztery pozostałe nieprawidłowe konfiguracje, a przyjął prawidłowe RN. W [ograniczonej pętli OpenMP](logs/limited.log) błąd w jednym z dwóch wątków dał zero zaakceptowanych liści, 2048 nierozstrzygniętych korzeni i INCOMPLETE. Błąd głównego wątku zakończył proces kodem 2 przed obliczeniami. Osobne wstrzyknięcie wyjątku w komórce zapisało przyczynę, korzeń i ścieżkę. Kontrole okresowe wymagają stabilnego środowiska wewnątrz obliczenia jednego korzenia.

### BBP dla bardzo małych perturbacji

W [thermal_bbp_perturb_from_diff](certify_qh_slab_r2.cpp#L902) pozostają kontrole wyznacznika i mianowników. Po sprawdzeniu wyznacznika dokładnie zerowa macierz przedziałowa daje zero. Samo zawieranie zera w przedziale nie wystarcza do użycia tej gałęzi.

Dla $0\le m<0{,}99$ korzystam z tożsamości

$$
1-\sqrt{1-m^2}=\frac{m^2}{1+\sqrt{1-m^2}} .
$$

Po prawej mianownik wynosi co najmniej 1. Unikamy odejmowania bliskich liczb i zachowujemy zaokrąglenia na zewnątrz. Dokładne $T_1,T_2$ są nieujemne, więc również $(T_1+T_2)/(2+T_1+T_2)$ jest nieujemne. Do oszacowania pierwiastka z góry wystarcza jego argument ograniczony z góry, dzięki monotoniczności pierwiastka. R2 pierwiastkuje górny koniec jako przedział punktowy. Ujemny górny koniec wciąż powoduje wyjątek. Ogólna procedura `iv_sqrt` nadal odrzuca ujemne argumenty.

* Dla $V_c=2I$ i $D=0$ otrzymałem dokładnie 0. Wszystkie siedem wyjątków BBP z testu R1 zniknęło. Pięć prób wokół $p=0.96065213$, $\theta=2.22283387$ zakończyło się poprawnie.
* Dla punktu kontrolnego oraz prostokąta o obu półszerokościach $2^{-32}$ wynik R2 to odpowiednio 0.22509881785394328 oraz 0.2250988021991476. Oddzielny rachunek przedziałowy F8f potwierdził dla nich granice przekraczające 0.225098944767.
* [Test małych wartości](logs/tiny.log) sprawdza 13 963 nierówności na dokładnych ułamkach. Obejmuje wszystkie potęgi od $2^{-1}$ do $2^{-1074}$, perturbacje diagonalne i pozadiagonalne, środki i osiem narożników przedziałów symetrycznych macierzy 2×2. Dla przedziałów testuje wskazane punkty, nie wyczerpuje ich wnętrza. [Drugi test](logs/exact.log) obejmuje 7245 par BBP oraz 12 000 norm śladowych 2×2. Nie stwierdziłem naruszeń.

### Ślad R2 i sprawdzenie topologii

[Producent](certify_qh_slab_r2.cpp#L1457) zapisuje wersję `F8A_LEAVES_R2` i stan COMPLETE lub INCOMPLETE. Kompletny ślad kończy się rekordem `END` z liczbą liści, trzema licznikami etapów i dokładnym minimum. [Kontroler](verify_topology.py) wymaga pełnych wierszy ASCII zakończonych LF, dokładnej liczby pól, kanonicznych liczb całkowitych i zapisów szesnastkowych zgodnych z produkcją GCC/Linux. Sprawdza ścisły próg binary64, górne ograniczenie $1/2$, zgodność metody i odcięcia, pokrycie dokładnie 2048 korzeni, stopkę i brak danych po niej. Wyświetla pełny wiersz najmniejszej granicy. Ślady R1 należy czytać narzędziem R1.

| Etap | Dozwolone odcięcia N |
|---|---|
| 1 | 0 |
| 2 | 128, 192, 256, 320, 384 |
| 3 | 288, 352, 416 |

[Próby formatu](logs/topology.log) wykorzystują rzeczywistą funkcję zapisu i sztuczne wartości granic. Poprawny przykład z 2050 liśćmi przeszedł. Wszystkie 33 mutacje zostały odrzucone. Pięć dawniej akceptowanych błędów to nadmiarowe cyfry maskujące lukę, niemożliwe N, obcięcie końcowego odcięcia, granica równa progowi R1 oraz wartość 0.6. Dodatkowo sprawdziłem kanoniczny zapis liczb w 71 278 rzeczywistych rekordach częściowych.

**Zakres kontroli.** Prawidłowo zapisana, lecz fałszywa wartość inna niż minimum może przejść kontrolę formatu i pokrycia. Test zawiera taki przykład. Stopka pomaga wykrywać uszkodzenia i niespójne liczniki. Arytmetykę liści trzeba weryfikować osobno.


## 2. Próby przy progu

Punkty startowe pochodzą z archiwalnego logu v0.12 i z [audytu R1](https://github.com/krzysztofpiech/horizon-information/tree/fab84615e17e98efc868231cde7930e53bf7d9e6/reviews/paper1/X_codex/F8a_R1_audit_v01). [Zamrożone tabele](tests/fixtures) są identyczne bajtowo z `logs/paths.tsv` i `logs/stress.tsv` tamtego audytu. Identyfikatory typu `s3_37000` wskazują próbkę logu. Współrzędne do porównania pochodzą z odtworzenia ścieżek binary64.

W [ograniczonym przejściu](logs/walk.log) sprawdzono 140 986 węzłów przed pierwszym wywołaniem Focka na danej gałęzi. 71 278 liści uzyskało certyfikację w etapie 1. Na 239 węzłach celowo przerwano rozwijanie drzewa. Wybrano 10 najmniejszych dodatnich zapasów tej części. Dodatkowo odtworzono 11 ścieżek z 163 wywołaniami etapu 2 i 52 wywołaniami etapu 3. Wszystkie zakończyły się certyfikacją. W oddzielnym teście wymuszono 75 ewaluacji na tych samych sztucznych prostokątach co w R1, po obu stronach progu.

| Próba | Granica R2 | Zapas do progu maszynowego | Niezależna dolna granica F8f, w dół |
|---|---:|---:|---:|
| Etap 1, korzeń 1981, ścieżka 60671 | 0.2250800107324068 | 1.07324e−8 | 0.303156373096 |
| Etap 2, s2_722000 | 0.22508388763104045 | 3.88763e−6 | 0.227175861850 |
| Etap 3, s3_37000 | 0.22508100916116186 | 1.00916e−6 | 0.225198554951 |
| Etap 3, punkt pilotowy z otoczeniem | 0.22508346213745914 | 3.46214e−6 | 0.225098402785 |
| Sztuczna, etap 1, próba 24 | 0.22508000000920481 | 9.20478e−12 | 0.303156372775 |
| Sztuczna, etap 2, próba 24 | 0.22508000000547082 | 5.47079e−12 | 0.227175838397 |
| Sztuczna, etap 3, próba 22 | 0.22508000000147457 | 1.47454e−12 | 0.225198546574 |

[Porównanie](logs/compare.log) potwierdza zgodność decyzji, odcięć i współrzędnych dla wszystkich 21 liści i 75 prób. Maksymalna zmiana dolnej granicy wyniosła $9.64\cdot10^{-14}$ w etapie 2. Wyniki etapów 1 i 3 były identyczne. Wśród prób sztucznych 33 przekroczyły próg, 42 wymagałyby dalszego rozstrzygnięcia. Ich współrzędne nie muszą odpowiadać liściom pełnego drzewa. [Wyniki liści](logs/paths.tsv) · [Próby przy progu](logs/stress.tsv)

**Dodatkowe kontrole**

* [Arb i Acb](logs/matrices.log) przy 180 bitach ponownie sprawdziły 24 wywołania obliczeń normy na rzeczywistych danych wewnętrznych R2, w tym ponowne próby po zmianie N. Granice defektu Grama, reszty i normy śladowej wystarczyły w każdym przypadku.
* [F8f w Arb](logs/arb.log) przy 220 bitach i N=352 potwierdził dla całego $Q_h$ wszystkie 12 badanych granic R2. To 7 odtworzonych liści, 3 dodatnie próby sztuczne i 2 przypadki regresji BBP. Metoda obejmuje prostokąt przez kontrolę narożników i reszty interpolacji różnicy stanów. Dla przypadku punktowego szerokości są zerowe. Kontrola korzysta z istniejących danych spektralnych F7d i odrębnej implementacji F8f. Pozostaje zależna od wspólnego modelu oraz poprawności wcześniejszych oszacowań spektralnych.
* [Testy z repozytorium](logs/upstream.log) potwierdzają stałe wymierne, zgodność 2048 prostokątów początkowych, 5021 przedziałów trygonometrycznych, 142 dodatkowe porównania i 10 000 diagnostycznych par BBP. Wszystkie 14 bezpośrednich prób etapu 3 z uzupełnienia Qwen/Kimi dało te same wyniki co R1. Dziewięć przekroczyło próg. Pozostałe pięć wymagałoby dalszego podziału, tak jak w R1.
* [Dodatkowy test Kimi](logs/kimi_r2.log) wykorzystuje [poprawioną kopię](tests/kimi_r2.cpp). W teście odziedziczonym z R1 porównanie końców cosinusa miało odwrócone minimum i maksimum, więc samemu licznikowi TRIG_SAMPLE_FAILURE z logu upstream nie można przypisać wartości dowodowej. W kopii R2 poprawiono porównanie i osobno sprawdzono w Arb 20 000 rzeczywistych przedziałów cosinusa, oba końce oraz wszystkie możliwe ekstrema. Wynik bez naruszeń. Ten dodatkowy test wykonałem w katalogu zakończonej [regresji](logs/driver.log) i włączyłem do skryptu jako ostatni krok.
* [Uzupełnienie AG/Neon](logs/supplement.log) potwierdziło dokładnymi ułamkami fizyczność zamrożonego wejścia w konwencji próżni $I$ oraz topologię 3297 zapisanych liści R1 dla korzeni 0, 500, 1878 i 2006. Liczbowo R2 przeliczył pięć najmniejszych granic etapu 1 i pięć etapu 2 z tej próbki oraz dwanaście rekordów etapu 3 z okolicy minimum. Wszystkie 22 przekroczyły próg. Dla ścieżki 16694 w korzeniu 2006 zapas etapu 2 wyniósł $2.06018\cdot10^{-6}$. Plik dwunastu komórek nie zawiera ścieżek. Nie wywodzę z niego pokrycia całej okolicy minimum.

Najmniejsza historyczna granica R0, 0.225080003664, zachowała się w zestawieniu bez przypisania do komórki. Nie utożsamiam jej z żadną badaną komórką ani z minimum R2.

## 3. Odtworzenie krótkich testów

Wymagane są Linux x86-64, GCC z OpenMP, Python 3.11 lub nowszy, python-flint, mpmath, NumPy, SciPy, Git, binutils, GNU coreutils, tar i unzip. [Środowisko testowe i pochodzenie danych](logs/sources.log) obejmują GCC 14.2.0, Python 3.12.14, python-flint 0.9.0, mpmath 1.3.0, NumPy 2.3.5 i SciPy 1.17.0. Odtworzony przez Arb plik JSON i wygenerowany z niego manifest zgadzają się z archiwum bajt po bajcie.

W katalogu R2 w klonie zawierającym historię obu przypiętych rewizji należy wykonać poniższe polecenia.

```bash
sha256sum -c SHA256SUMS
bash run_short.sh
bash run_supplement.sh
```

[Zestaw główny](run_short.sh) pobiera z lokalnej historii Git zależności z `7d802815b531114de31dd0b31acd9b63ec5d5b07`. [Uzupełnienie](run_supplement.sh) używa później dodanych próbek z `52dbbf9b985c08997070a7521d25147eb79ed548`. Do obu skryptów można przekazać ścieżkę innego klonu jako pierwszy argument. Każdy skrypt pracuje w nowym katalogu tymczasowym i wypisuje jego nazwę. Logi pozostają w podkatalogu `logs` lub w pliku `supplement.log`. Tabele `paths.tsv` i `stress.tsv` z audytu używają pojedynczej spacji jako separatora. Plik liści R2 używa tabulatorów.

Oba powyższe skrypty działają w ograniczonym zakresie. Program produkcyjny otrzymuje w testach wyłącznie błędne pary wejście–próg. Próby z poprawnymi danymi używają jego funkcji, ograniczonej kopii pętli lub pojedynczych prostokątów. W [logu kompilacji](logs/compiler.log) trzy komunikaty `#error` są oczekiwanym skutkiem prób z `-ffast-math`, `-ffinite-math-only` i `-DNDEBUG`. Produkcyjny wariant skompilował się bez ostrzeżeń. Skan dezasemblacji nie wykrył instrukcji FMA.

## 4. Warunki pełnego replayu

1. Na docelowej maszynie powtórzyć powyższe testy oraz [testy wznowienia](run_checkpoint_tests.sh). Zachować flagi z [bieżącego logu kompilacji](checkpoint_logs/build.log), wersje narzędzi, skrót binarium, wejście i liczbę wątków. Bezpośrednie sprawdzenie MXCSR dotyczy x86. Nie testowałem innych architektur.
2. Użyć [kontrolera z zapisem postępów](CHECKPOINTS.md) i nowego katalogu stanu. Archiwizować stdout oraz stderr poza tym katalogiem. Dotychczasowe bezpośrednie wywołanie C++ z argumentami wejście, próg, liczba wątków i plik TSV pozostaje dostępne. Zapisuje ślad dopiero po obliczeniach i nie obsługuje wznowienia.
3. Wymagać kodu wyjścia 0, zera nierozstrzygniętych komórek, zera błędów FP i numerycznych, nagłówka COMPLETE oraz pozytywnego wyniku `python verify_topology.py leaves.tsv`. Porównać liczniki i minimum z logiem procesu. Zarchiwizować dokładne współrzędne, ścieżki i skróty plików.
4. Najmniejsze dodatnie zapasy z pełnego śladu oraz wszystkie zmienione decyzje poddać osobnemu sprawdzeniu liczbowemu. Zakres ewentualnego niezależnego replayu publikacyjnego trzeba raportować jawnie. Testy w tym katalogu uzasadniają rozpoczęcie pełnego przebiegu, lecz nie dowodzą jeszcze wyniku dla całej dziedziny.
