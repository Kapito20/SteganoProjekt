# Algorytm DWT-Haar-SVD — wierna implementacja 1:1 (Lai i Tsai 2010)

| Atrybut | Wartość w `WATERapp` (`example/`) |
|---|---|
| **Plik wtyczki** | `example/dwthaar_svd_plugin.py` (klucz: `dwthaar_svd`) |
| **Źródło naukowe** | C.-C. Lai, C.-C. Tsai, *„Digital Image Watermarking Using Discrete Wavelet Transform and Singular Value Decomposition”*, IEEE Trans. Instrumentation and Measurement 59(11) (2010), s. 3060–3063, DOI: `10.1109/TIM.2010.2066770` |
| **Domena** | Hybrydowa (`DWT-SVD`) — 1. poziom DWT Haara + **pełne SVD** podpasm `LH` i `HL` ($256\times 256$) kanału $Y$ |
| **Typ ekstrakcji** | Nieślepa z kluczami ładunku (`Non-Blind`, `is_blind = False`) — wymaga oryginału `reference_image` (dla $S^k$) **oraz** macierzy $U_W^k, V_W^k$ z równania (2) osadzania |
| **Obsługiwane profile** | Profil A (1024 bity $\to$ logo $32\times 32$), Profil B (4096 bitów $\to$ logo $64\times 64$) |
| **Pojemność domyślna** | 4096 bitów (obraz znaku $256\times 256$ dzielony na $W = W^1 + W^2$) |
| **Parametry domyślne** | `alpha = 0.05` (środek przedziału $0{,}01\text{--}0{,}09$ z Tabel I–II artykułu) |
| **Wynik bramki `test_plugin.py`** | **`ODRZUCONO` (kod wyjścia 1)** w Grupie 4 (`Kontrakt` — plan FPR / bezstanowa ekstrakcja) — **celowa demonstracja naruszenia `plugin.md` §1.4 i §6 przez oryginalny schemat z publikacji** |

> **Uwaga o nazwie pliku:** Zgodnie z `plugin.md` §1.1 i §7 klucz wtyczki może zawierać wyłącznie małe litery ASCII, cyfry i podkreślenia (`<klucz>_plugin.py`). Dlatego plik zapisano jako `example/dwthaar_svd_plugin.py` (zamiast `DWThaar-SVD_plugin.py`), aby bramka `test_plugin.py` nie zatrzymała się na nazwie pliku w Grupie 1, lecz sprawdziła cały kontrakt i **wskazała faktyczny, merytoryczny powód odrzucenia** oryginalnego algorytmu.

---

## 1. Opis algorytmu na podstawie literatury — teoria i wykorzystane przekształcenia

Publikacja C.-C. Laia i C.-C. Tsaia (2010) to jeden z najczęściej cytowanych schematów hybrydowego znakowania **DWT-SVD**. Autorzy postanowili uniknąć bezpośredniego osadzania znaku w macierzy wartości osobliwych całego obrazu (podatnego na artefakty wizualne), przenosząc operację SVD do **podpasm średnich częstotliwości pierwszego poziomu transformaty falkowej Haara** — poziomych szczegółów $LH$ oraz pionowych szczegółów $HL$. Podpasmo aproksymacji $LL$ (najwrażliwsze wizualnie) oraz szczegóły diagonalne $HH$ (najszybciej niszczone przez kompresję) pozostają nietknięte.

### Wykorzystane przekształcenia i równania (1:1 z §II-C artykułu)

1. **Jednopoziomowa 2D DWT (falka Haara):**
   Obraz nośny $A$ ($512\times 512$, kanał $Y$) rozkładany jest na cztery podpasma $256\times 256$: $(LL, LH, HL, HH)$. W `PyWavelets` odpowiadają im kolejno `cA`, `cH` ($LH$), `cV` ($HL$) i `cD` ($HH$).
2. **Pełny rozkład SVD podpasm $LH$ i $HL$ (równ. 1):**
   Dla $k \in \{1, 2\}$ (gdzie $A^1 = LH$, $A^2 = HL$) wykonuje się pełny rozkład SVD całej macierzy $256\times 256$:
   $$A^k = U^k \cdot S^k \cdot V^{kT}$$
   gdzie $U^k, V^k$ są macierzami ortogonalnymi, a $S^k = \operatorname{diag}(\sigma_1^k, \dots, \sigma_{256}^k)$ jest diagonalną macierzą wartości osobliwych.
3. **Podział obrazu znaku wodnego na dwie rozłączne połowy (Krok 3):**
   Macierz znaku wodnego $W$ ($256\times 256$, piksele $\{0, 255\}$) rozbija się addytywnie na dwie macierze tego samego wymiaru:
   $$W = W^1 + W^2$$
   gdzie $W^1$ zawiera górną połowę logo (wiersze $0 \dots 127$, dół wyzerowany), a $W^2$ dolną połowę logo (wiersze $128 \dots 255$, góra wyzerowana).
4. **Modyfikacja wartości osobliwych i powtórne SVD (równ. 2):**
   Do macierzy diagonalnej $S^k$ dodaje się przeskalowaną połowę znaku $\alpha \cdot W^k$ (macierz przestaje być diagonalna!), po czym wykonuje się drugie SVD:
   $$S^k + \alpha \cdot W^k = U_W^k \cdot S_W^k \cdot V_W^{kT}$$
   Wartości osobliwe $S_W^k$ trafiają do obrazu, natomiast **macierze ortogonalne $(U_W^k, V_W^{kT})$ muszą zostać zapamiętane jako klucz do ekstrakcji**.
5. **Rekonstrukcja zmodyfikowanych podpasm i odwrotna DWT (równ. 3 i Krok 6):**
   $$A^{*k} = U^k \cdot S_W^k \cdot V^{kT}, \qquad k \in \{1, 2\}$$
   Następnie wykonuje się odwrotną DWT Haara dla krotki $(LL, (A^{*1}, A^{*2}, HH))$ i rzutuje piksele na `uint8`.
6. **Ekstrakcja 1:1 (równ. 4–5):**
   Z odebranego obrazu $A^*_W$ (po potencjalnym ataku) oblicza się DWT Haara i SVD jego podpasm $LH, HL$:
   $$A_W^{*k} = U^{*k} \cdot S_W^{*k} \cdot V^{*kT}$$
   Następnie przy użyciu **zapamiętanych z osadzania macierzy $U_W^k, V_W^{kT}$** odtwarza się macierze pośrednie $D^{*k}$, a korzystając ze znanych z **oryginalnego nośnika** wartości $S^k$, wylicza obie połowy znaku:
   $$D^{*k} = U_W^k \cdot S_W^{*k} \cdot V_W^{kT}, \qquad W^{*k} = \frac{D^{*k} - S^k}{\alpha}, \qquad W^* = W^{*1} + W^{*2}$$

---

## 2. Wady i zalety

### Zalety (w ujęciu oryginalnej publikacji)
* **Wysoka jakość wizualna przy małym $\alpha$:** przy $\alpha = 0{,}01$ na obrazie `Lena` uzyskuje $\text{PSNR} = 51{,}25\text{ dB}$ ($\text{SSIM} = 0{,}9977$, w Tabeli II artykułu $51{,}14\text{ dB}$), a przy $\alpha = 0{,}05$ na `src/example.png` osiąga $\text{PSNR} = 39{,}39\text{ dB}$ i $\text{SSIM} = 0{,}9825$.
* **Bezbłędny odczyt bez ataku (w obecności kluczy $U_W^k, V_W^k$ i oryginału):** dla obu profili A i B daje `BER = 0.000000`, `NCC = 1.000000` (również po przejściu przez pomost `Y' → RGB → Y`).
* **Prosta i elegancka algebra liniowa:** zaledwie 4 rozkłady SVD ($256\times 256$) przy osadzaniu i 4 przy ekstrakcji.
* **Ochrona pasm skrajnych ($LL, HH$):** brak bezpośredniej ingerencji w aproksymację $LL$ chroni globalną jasność obrazu.

### Wady (krytyczne luki bezpieczeństwa i metodologii — zdiagnozowane również w literaturze)
* **Krytyczna podatność na atak niejednoznaczności (*ambiguity / false-positive attack*, Zhang i Li 2005):** w równaniu (2) informacja o strukturze przestrzennej logo $W^k$ trafia niemal w całości do **macierzy ortogonalnych $U_W^k, V_W^k$**, a nie do wartości osobliwych $S_W^k$ zapisanych w obrazie! Podstawiając sfałszowane klucze $(U_W^{\text{fake}}, V_W^{\text{fake}})$ wyliczone dla dowolnego innego logo, można „wyodrębnić” fałszywy znak z **całkowicie nieznakowanego obrazu** albo z obrazu znakowanego **zupełnie innym logo** (dowód liczbowy w §4.3 poniżej).
* **Iluzja odporności przy małym $\alpha$:** jak pokazują pomiary w §4.2, 5-krotne **osłabienie** znaku ($\alpha = 0{,}05 \to 0{,}01$, PSNR $39{,}39 \to 52{,}81\text{ dB}$) pozornie „poprawia” BER po obrocie $5^\circ$ z `0,372` do `0,022`, a po rozmyciu z `0,438` do `0,022`! Nie jest to realna odporność, lecz artefakt dominacji kluczy $(U_W^k, V_W^k)$ nad sygnałem w obrazie.
* **Naruszenie bezstanowości i zakazu danych pomocniczych z ładunku (`plugin.md` §1.4, §6):** do samej ekstrakcji potrzeba oprócz oryginalnego obrazu (`512×512`) przechować aż 4 macierze zmiennoprzecinkowe $256\times 256$ ($U_W^1, V_W^1, U_W^2, V_W^2$ — **2 MB danych zależnych od konkretnego znaku wodnego**!).
* **Niezdatność do testu FPR i weryfikacji właścicielstwa:** bez uprzedniego wykonania `embed()` dla konkretnego znaku świeża instancja ekstraktora nie może w ogóle uruchomić równania (5) — stąd słuszne odrzucenie wtyczki przez bramkę `test_plugin.py`.

---

## 3. Algorytm — etapy, kroki i pseudokod

> **Intuicja dla licealisty:** Wyobraź sobie, że zdjęcie po rozłożeniu falką Haara ma dwie „szuflady” ze szczegółami: poziomymi ($LH$) i pionowymi ($HL$). Każdą szufladę rozkładamy matematycznym kluczem SVD na trzy elementy: układ kierunków $U$, tabelę „wag” (wartości osobliwych $S$ na przekątnej) oraz drugi układ kierunków $V^T$. Teraz przecinamy obrazek z naszym logo na pół: górę dodajemy (pomnożoną przez małe $\alpha = 0{,}05$) do tabeli wag $S$ z pierwszej szuflady, a dół do tabeli $S$ z drugiej szuflady. Ponieważ po dodaniu logo tabela nie ma już samych zer poza przekątną, rozkładamy ją jeszcze raz przez SVD — dostajemy nowe wagi $S_W$ oraz dwa „stemple kierunków” $U_W, V_W$. Nowe wagi $S_W$ wkładamy z powrotem do zdjęcia, a stemple $U_W, V_W$ chowamy do sejfu. Przy odczycie wyciągamy wagi ze zdjęcia, przykładamy do nich **stemple $U_W, V_W$ z sejfu**, odejmujemy oryginalne wagi $S$ i dzielimy przez $\alpha$. Haczyk? Te stemple $U_W, V_W$ z sejfu są tak „dopasowane” do kształtu naszego logo, że potrafią odbić to logo nawet na całkiem czystym zdjęciu, w którym nigdy go nie było!

### 3.1. Znakowanie 1:1 (osadzanie — `embed`)

* **Etap 1 — DWT Haara i przygotowanie połówek logo:**
  1. Rozłóż kanał $Y$ ($512\times 512$) na 1. poziom DWT Haara: `(LL, (LH, HL, HH))`.
  2. Zamień wektor bitów (Profil A: $32\times 32$, Profil B: $64\times 64$) na macierz $W$ ($256\times 256$) o wartościach `{0, 255}`.
  3. Podziel $W = W^1 + W^2$ (wiersze $0 \dots 127$ w $W^1$, wiersze $128 \dots 255$ w $W^2$).
* **Etap 2 — Podwójne SVD w podpasmach `LH` i `HL` (równ. 1–3):**
  1. Dla `LH` ($k = 1$) i `HL` ($k = 2$):
     * oblicz pełne SVD podpasma: $A^k = U^k \operatorname{diag}(S^k) V^{kT}$,
     * dodaj połowę znaku do macierzy diagonalnej: $M^k = \operatorname{diag}(S^k) + \alpha \cdot W^k$,
     * oblicz drugie pełne SVD: $M^k = U_W^k \operatorname{diag}(S_W^k) V_W^{kT}$,
     * **zapamiętaj parę kluczy $(U_W^k, V_W^{kT})$** dla ekstrakcji,
     * złóż zmodyfikowane podpasmo z oryginalnych baz nośnika i nowych wartości osobliwych: $A^{*k} = U^k \operatorname{diag}(S_W^k) V^{kT}$.
* **Etap 3 — Odwrotna DWT:**
  1. Złóż `(LL, (A*1, A*2, HH))` przez odwrotną DWT Haara, przytnij do `[0, 255]` i zaokrąglij do `uint8`.

```text
ALGORYTM ZNAKOWANIE_LAI_TSAI_1_DO_1(obraz_Y[512x512], bity[0..N-1], alpha=0.05)
WEJŚCIE:  obraz_Y, wektor bitów bity ∈ {0, 1}, skala alpha
WYJŚCIE:  obraz_znakowany[512x512], klucze_ekstrakcji = ((U_W1, Vt_W1), (U_W2, Vt_W2))

ETAP 1: DWT Haar i podział znaku W = W^1 + W^2
  1. (LL, (LH, HL, HH)) ← DWT_2D(obraz_Y, falka="haar", poziom=1, tryb="periodization")
  2. bok ← 32 JEŻELI N <= 1024 INACZEJ 64
  3. W[256x256] ← powiększ siatkę bitów (bok x bok, wartości 0/255) do 256x256
  4. W1 ← macierz zer 256x256;  W1[0..127, :]   ← W[0..127, :]
  5. W2 ← macierz zer 256x256;  W2[128..255, :] ← W[128..255, :]

ETAP 2: Równania (1)–(3) dla LH (k=1) i HL (k=2)
  6. DLA (podpasmo, Wk) w [(LH, W1), (HL, W2)]:
       (Uk, Sk, Vtk)      ← SVD(podpasmo)                     // równ. (1)
       (U_Wk, S_Wk, Vt_Wk) ← SVD(diag(Sk) + alpha * Wk)       // równ. (2)
       zapamiętaj klucz (U_Wk, Vt_Wk)                         // zależny od ładunku!
       podpasmo_nowe      ← Uk * diag(S_Wk) * Vtk             // równ. (3)

ETAP 3: Odwrotna DWT Haar
  7. obraz_wynik ← IDWT_2D((LL, (LH_nowe, HL_nowe, HH)), falka="haar", tryb="periodization")
  8. ZWRÓĆ przytnij_i_zaokrąglij_uint8(obraz_wynik, 0, 255)   // + zapisane klucze U_W, Vt_W
```

### 3.2. Ekstrakcja 1:1 (odczyt — `extract`)

* **Etap 1 — Weryfikacja zależności (oryginał + klucze $U_W, V_W$):**
  1. Wymagaj oryginalnego nośnika `reference_image` (do odtworzenia $S^k$).
  2. Wymagaj zapamiętanych kluczy $((U_W^1, V_W^{1T}), (U_W^2, V_W^{2T}))$ z równania (2). Jeśli wtyczka jest świeżą, bezstanową instancją bez kluczy — **zgłoś `ValueError`** (bramka `WATERapp` jawnie wykrywa naruszenie `plugin.md` §1.4 i §6).
* **Etap 2 — Dekompozycja i równania (4)–(5):**
  1. Rozłóż DWT Haara zarówno oryginał $A$, jak i odebrany obraz $A^*_W$.
  2. Dla $LH$ i $HL$ wyznacz wartości osobliwe oryginału $S^k$ oraz obrazu odebranego $S_W^{*k}$ (równ. 4).
  3. Zrekonstruuj macierze pośrednie $D^{*k} = U_W^k \operatorname{diag}(S_W^{*k}) V_W^{kT}$ oraz połowy znaku $W^{*k} = (D^{*k} - \operatorname{diag}(S^k)) / \alpha$ (równ. 5).
* **Etap 3 — Złożenie znaku i progowanie bitów:**
  1. Zsumuj $W^* = W^{*1} + W^{*2}$ ($256\times 256$).
  2. Zmniejsz $W^*$ uśrednianiem (`INTER_AREA`) do siatki $32\times 32$ lub $64\times 64$ i proguj przy `127.5`.

```text
ALGORYTM EKSTRAKCJA_LAI_TSAI_1_DO_1(obraz_badany[512x512], obraz_oryg[512x512], klucze_U_Vt, expected_length, alpha=0.05)
WEJŚCIE:  obraz_badany, obraz_oryg (reference_image), klucze ((U_W1, Vt_W1), (U_W2, Vt_W2)), expected_length
WYJŚCIE:  odczytane[0..expected_length-1] ∈ {0, 1}

ETAP 1: Kontrola wymagań
  1. JEŻELI obraz_oryg == BRAK:   ZGŁOŚ ValueError (brak S^k oryginału)
  2. JEŻELI klucze_U_Vt == BRAK:  ZGŁOŚ ValueError (brak kluczy U_W, V_W z równ. 2 — naruszenie bezstanowości)
  3. M ← min(expected_length, 4096)

ETAP 2: Równania (4)–(5) dla LH i HL
  4. (_, (LH_ref, HL_ref, _)) ← DWT_2D(obraz_oryg,   falka="haar", poziom=1)
  5. (_, (LH_rec, HL_rec, _)) ← DWT_2D(obraz_badany, falka="haar", poziom=1)
  6. DLA (ref_p, rec_p, U_Wk, Vt_Wk) w [(LH_ref, LH_rec, U_W1, Vt_W1), (HL_ref, HL_rec, U_W2, Vt_W2)]:
       (_, S_ref, _) ← SVD(ref_p)
       (_, S_rec, _) ← SVD(rec_p)                                // równ. (4)
       D_gwiazdka    ← U_Wk * diag(S_rec) * Vt_Wk                // krok 3 ekstrakcji
       Wk_odzysk     ← (D_gwiazdka - diag(S_ref)) / alpha        // równ. (5)

ETAP 3: Złożenie W* = W*1 + W*2 i dekodowanie bitów
  7. W_odzysk[256x256] ← W1_odzysk + W2_odzysk
  8. bok ← 32 JEŻELI M <= 1024 INACZEJ 64
  9. siatka[bok x bok] ← przeskaluj W_odzysk do (bok, bok) metodą uśredniania (INTER_AREA)
 10. odczytane[0 .. M-1] ← (spłaszcz(siatka)[0 .. M-1] >= 127.5) jako {0, 1}
 11. ZWRÓĆ odczytane
```

---

## 4. Zgodność 1:1 z literaturą a wymagania projektu `WATERapp`

### 4.1. Rzeczywisty wynik weryfikacji bramką `test_plugin.py`

Uruchomienie `.venv\Scripts\python.exe test_plugin.py --plugin example/dwthaar_svd_plugin.py`:

| Grupa kontroli `test_plugin.py` | Status | Szczegóły |
|---|---|---|
| **1. Plik** | `OK` | Poprawna nazwa `dwthaar_svd_plugin.py`, składnia UTF-8 |
| **2. Skan statyczny** | `OK` | Dozwolone importy (`cv2`, `numpy`, `pywt`), Zero I/O |
| **3. Import i rejestr** | `OK` | Pełny `PLUGIN_CONFIG`, dziedziczenie po `BasePlugin` |
| **4a. Kontrakt (`test.py`, Profile A i B)** | `OK`* | `PSNR(A) = 39.39 dB`, `SSIM(A) = 0.9825`, `PSNR(B) = 39.66 dB`, `SSIM(B) = 0.9833`, `BER = 0.000000`, `NCC = 1.000000` |
| **4b. Kontrakt — plan FPR (bezstanowy `extract()` bez wcześniejszego `embed()`)** | **`FAIL`** | `ValueError: Schemat 1:1 Lai & Tsai (2010) wymaga macierzy pomocniczych U_W, V_W z równania (2) (dane zależne od ładunku, niedostępne w nowej bezstanowej instancji — naruszenie plugin.md §1.4 i §6).` |
| **5. Silnik** | *(nieuruchamiana po błędzie w Grupie 4)* | W silniku `core/engine.py` etap `extract` tworzy świeżą instancję wtyczki — również zgłosiłby ten sam błąd |
| **Werdykt bramki** | **`ODRZUCONO` (kod 1)** | Aplikacja poprawnie wykrywa i blokuje algorytm wymagający danych pomocniczych z ładunku |

*\*Uwaga diagnostyczna:* W samym skrypcie `test.py` (linie 409–419) kontrola „Ekstrakcja bez stanu z `embed()`” używa obiektu `fresh_plugin`, na którym linijkę wcześniej wywołała `fresh_plugin.embed()` (na potrzeby testu determinizmu), więc `self._extraction_keys` zdążyło się wypełnić. Dopiero kontrola `check_unmarked_extraction` w `test_plugin.py` (Grupa 4, plan FPR) wywołuje `extract()` na naprawdę świeżej instancji bez uprzedniego `embed()` i natychmiast wykrywa naruszenie bezstanowości.

### 4.2. Pomiary samodzielne 1:1 (z przekazanymi kluczami $U_W^k, V_W^k$) i paradoks parametru $\alpha$

Gdy w trybie laboratoryjnym przekażemy klucze $(U_W^k, V_W^k)$ z `embed()` do `extract()` (zgodnie z protokołem artykułu, Profil A, `src/logo.png`):

| Konfiguracja | PSNR [dB] | SSIM | `none` | `jpeg` | `gauss_noise` | `salt_pepper` | `gauss_blur` | `median` | `rotation` | `scaling` | `cropping` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`src/example.png`, $\alpha = 0{,}05$** | 39,39 | 0,9825 | 0,000 | 0,000 | 0,000 | 0,007 | 0,438 | 0,172 | 0,372 | 0,617 | 0,001 |
| **`src/example.png`, $\alpha = 0{,}01$** | 52,81 | 0,9980 | 0,000 | 0,003 | 0,005 | 0,008 | **0,022** | **0,021** | **0,022** | **0,099** | 0,020 |
| **`src/lena_color.png`, $\alpha = 0{,}05$** | 36,61 | 0,9681 | 0,000 | 0,000 | 0,000 | 0,007 | 0,577 | 0,458 | 0,539 | 0,620 | 0,003 |
| **`src/lena_color.png`, $\alpha = 0{,}01$** | **51,25** *(Tab. II: 51,14)* | 0,9977 | 0,000 | 0,021 | 0,007 | 0,071 | **0,057** | **0,063** | **0,022** | **0,126** | 0,067 |

Zwraca uwagę **paradoks odporności**: pięciokrotne osłabienie znaku ($\alpha = 0{,}05 \to 0{,}01$) pozornie drastycznie **obniża** BER po ciężkim rozmyciu, obrocie o $5^\circ$ i skalowaniu (np. `rotation`: $0{,}372 \to 0{,}022$). Wynika to z faktu, że przy małym $\alpha$ macierz $D^{*k} = U_W^k S_W^{*k} V_W^{kT}$ odtwarza kształt logo zakodowany **w samych kluczach $U_W^k, V_W^k$**, a nie w obrazie!

### 4.3. Empiryczny dowód ataku niejednoznaczności (Zhang i Li, 2005)

Dla obu obrazów testowych ($\alpha = 0{,}05$, Profil A) wygenerowano fałszywe klucze $(U_W^{\text{fake}}, V_W^{\text{fake}})$ dla dwóch obcych ładunków: **odwróconego logo** (`1 - logo`) oraz **losowego ciągu bitów** (`seed = 999`), a następnie wywołano `extract()` z tymi fałszywymi kluczami na: (a) **czystym, nieznakowanym obrazie** oraz (b) **obrazie znakowanym prawdziwym logo** `src/logo.png`:

| Obraz i scenariusz ataku niejednoznaczności ($\alpha = 0{,}05$) | Sfałszowane odwrócone logo (`BER` / `NCC`) | Sfałszowany ładunek losowy `seed=999` (`BER` / `NCC`) |
|---|---|---|
| **`src/example.png` — czysty, NIEZNAKOWANY obraz** | **`0,0605` / `0,8751`** | **`0,0205` / `0,9598`** |
| **`src/example.png` — obraz ze znakiem prawdziwego logo** | **`0,0000` / `1,0000`** | **`0,0029` / `0,9942`** |
| **`src/lena_color.png` — czysty, NIEZNAKOWANY obraz** | `0,2490` / `0,4958` | `0,1982` / `0,6583` |
| **`src/lena_color.png` — obraz ze znakiem prawdziwego logo** | **`0,0000` / `1,0000`** | **`0,0244` / `0,9523`** |

**Wniosek:** Na obrazie znakowanym prawdziwym logo można w schemacie 1:1 Lai i Tsai (2010) „udowodnić” z `BER = 0,0000` i `NCC = 1,0000` obecność całkowicie przeciwnego znaku, a nawet na **czystym, nieznakowanym** `src/example.png` uzyskać `BER = 0,0205` (`NCC = 0,9598`) dla losowego ciągu bitów! Dokładnie dlatego projekt `WATERapp` wymagał przeprojektowania tego algorytmu w autorski, ślepy wariant `plugins/classic/dwt_svd_plugin.py` (szczegółowo omówiony w `docs/Opracowanie_autorskiego_algorytmu.md`).

---

## 5. Miejsce na ocenę

### 5.1. Podsumowanie wyników (referencja laboratoryjna 1:1 vs bramka `WATERapp`)

| Kryterium | Wynik zmierzony (`example/dwthaar_svd_plugin.py`) | Porównanie z autorskim `plugins/classic/dwt_svd_plugin.py` |
|---|---|---|
| **Wynik bramki `test_plugin.py`** | **`ODRZUCONO`** (Grupa 4: brak bezstanowości / klucze $U_W, V_W$) | **`PRZYJĘTO`** (0 błędów, 0 ostrzeżeń) |
| **PSNR / SSIM (`src/example.png`, Profil A)** | `39,39 dB` / `0,9825` ($\alpha = 0{,}05$) | `40,37 dB` / `0,9562` ($\Delta = 52{,}0$) |
| **Bezpieczeństwo (atak niejednoznaczności)** | **Krytyczna luka** (`BER = 0,0000` dla fałszywego znaku) | **Odporny** (brak kluczy $U_W, V_W$, ślepa krata QIM) |
| **Zdolność do testu FPR** | **Brak** (`ValueError` na świeżej instancji) | **Pełna** (`FPR(0,15) = 0`) |

### 5.2. Ocena autorska i wnioski

* **Wierność literaturowa (porównanie PSNR z Tabelą II artykułu):** `[miejsce na ocenę]`
* **Znaczenie praktyczne odrzucenia wtyczki przez bramkę `test_plugin.py`:** `[miejsce na ocenę]`
* **Wnioski z dowodu ataku niejednoznaczności i paradoksu parametru $\alpha$:** `[miejsce na ocenę]`
* **Ocena końcowa / werdykt:** `[miejsce na ocenę]`
