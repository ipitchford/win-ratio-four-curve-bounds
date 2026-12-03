# Licences

## Text, figures, certificates and code: CC0 1.0

To the extent possible under law, the author (Anonymous) has waived all copyright and related or neighbouring rights to the manuscript, figure, certificates, documentation and code in this package, except the files listed under "Third-party data" below. Full legal text: <https://creativecommons.org/publicdomain/zero/1.0/legalcode>.

## Code: MIT, as an alternative

Anyone who prefers a licence to a waiver may use the files in `code/` under the MIT licence:

Copyright (c) 2026 Anonymous

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

## Third-party data: GPL-2.0-or-later

`data/risk_sets.csv`, `data/patient_exits.csv`, `data/raw_km.csv` and `data/colon_one_year_linked.csv` are derived from the `colon_lev` and `hfaction` datasets of the R package `rmt` version 1.0 by Lu Mao (<https://CRAN.R-project.org/package=rmt>), which is licensed under the GNU General Public License, version 2 or (at your option) any later version. These four derived files are distributed under the same terms, without warranty. Licence text: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>. The source of these files is the `rmt` package itself, together with `code/extract_risk_sets.py`, which rebuilds them from it.

## Not included

The WinKM repository (<https://github.com/lmaowisc/winkm>) carries no licence. None of its files is included. `code/fetch_winkm_inputs.py` and the R scripts download the needed files from commit 18b474ceba470be2b9048bd17b9d5e5b8b675c15 and check them.
