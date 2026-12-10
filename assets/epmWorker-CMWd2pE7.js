(function() {
	// src/renderer/src/physics/constants.ts
	/**
	* Costanti fisiche: unico file dell'app che le definisce.
	* Unità di lavoro: lunghezze in Å, numeri d'onda in Å⁻¹, energie in eV.
	*/
	/** ħ²/2m₀ in eV·Å² (progetto.md «Notazione»; dispensa P3 formulario, «Scatola 1D»: 3,81). */
	const HBAR2_OVER_2M0 = 3.80998;
	/** Rydberg in eV (progetto.md «Notazione»). */
	const RYDBERG_EV = 13.6057;
	/** Costante di Boltzmann k_B in J·K⁻¹ (CODATA 2018, valore esatto SI). */
	const KB_J_K = 1380649e-29;
	/** Unità di massa atomica (1 u) in kg (CODATA 2018). */
	const AMU_KG = 16605390666e-37;
	/** Conversione da frequenza ν (THz) a energia ħω = hν (meV): 1 THz ↔ 4,13567 meV. */
	const THZ_TO_MEV = 4.135667696;
	/** Converte una massa atomica in u.m.a. in kg. */
	function amuToKg(massAmu) {
		return massAmu * AMU_KG;
	}
	/** Carica elementare e in C (valore esatto SI). */
	const E_CHARGE_C = 1602176634e-28;
	/**
	* hc in keV·Å (CODATA 2018: 12,398 419 84…). La dispensa «Struttura cristallina»
	* arrotonda a 12,4 (r. 1410, 1472): λ[Å] ≃ 12,4/E[keV] e λ_min[Å] ≃ 12,4/V[kV].
	*/
	const HC_KEV_ANG = 12.39842;
	// src/renderer/src/physics/linalg.ts
	/** Matrice reale simmetrica n×n di zeri. */
	function realSymmetricMatrix(n) {
		if (!Number.isInteger(n) || n < 0) throw new RangeError(`dimensione non valida: ${n}`);
		return {
			kind: "real-symmetric",
			n,
			data: new Float64Array(n * n)
		};
	}
	/** Matrice hermitiana complessa n×n di zeri. */
	function complexHermitianMatrix(n) {
		if (!Number.isInteger(n) || n < 0) throw new RangeError(`dimensione non valida: ${n}`);
		return {
			kind: "complex-hermitian",
			n,
			re: new Float64Array(n * n),
			im: new Float64Array(n * n)
		};
	}
	/** Autovalori (crescenti) e autovettori di una matrice hermitiana. */
	function eigh(matrix, options = {}) {
		const wantVectors = options.vectors ?? true;
		switch (matrix.kind) {
			case "real-symmetric": return eighRealSymmetric(matrix, wantVectors);
			case "complex-hermitian": return eighComplexHermitian(matrix, wantVectors);
		}
	}
	const MAX_QL_ITERATIONS = 100;
	function eighRealSymmetric(matrix, wantVectors) {
		const n = matrix.n;
		if (matrix.data.length !== n * n) throw new RangeError("eigh: dati della matrice di lunghezza errata");
		checkSymmetric(matrix);
		if (n === 0) return {
			values: /* @__PURE__ */ new Float64Array(0),
			vectors: wantVectors ? {
				n: 0,
				count: 0,
				re: /* @__PURE__ */ new Float64Array(0),
				im: null
			} : null
		};
		const V = Float64Array.from(matrix.data);
		const d = new Float64Array(n);
		const e = new Float64Array(n);
		tred2(n, V, d, e);
		tql2(n, V, d, e, wantVectors);
		if (!wantVectors) return {
			values: d,
			vectors: null
		};
		const re = new Float64Array(n * n);
		for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) re[j * n + i] = V[i * n + j];
		return {
			values: d,
			vectors: {
				n,
				count: n,
				re,
				im: null
			}
		};
	}
	function checkSymmetric(matrix) {
		const { n, data } = matrix;
		let scale = 0;
		for (let i = 0; i < n * n; i++) scale = Math.max(scale, Math.abs(data[i]));
		const tol = 1e-12 * Math.max(scale, Number.MIN_VALUE);
		for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (Math.abs(data[i * n + j] - data[j * n + i]) > tol) throw new Error(`eigh: matrice non simmetrica in (${i}, ${j})`);
	}
	/** Householder: riduce V (simmetrica) a tridiagonale; d diagonale, e sottodiagonale. */
	function tred2(n, V, d, e) {
		for (let j = 0; j < n; j++) d[j] = V[(n - 1) * n + j];
		for (let i = n - 1; i > 0; i--) {
			let scale = 0;
			let h = 0;
			for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
			if (scale === 0) {
				e[i] = d[i - 1];
				for (let j = 0; j < i; j++) {
					d[j] = V[(i - 1) * n + j];
					V[i * n + j] = 0;
					V[j * n + i] = 0;
				}
			} else {
				for (let k = 0; k < i; k++) {
					d[k] /= scale;
					h += d[k] * d[k];
				}
				let f = d[i - 1];
				let g = Math.sqrt(h);
				if (f > 0) g = -g;
				e[i] = scale * g;
				h -= f * g;
				d[i - 1] = f - g;
				for (let j = 0; j < i; j++) e[j] = 0;
				for (let j = 0; j < i; j++) {
					f = d[j];
					V[j * n + i] = f;
					g = e[j] + V[j * n + j] * f;
					for (let k = j + 1; k <= i - 1; k++) {
						g += V[k * n + j] * d[k];
						e[k] += V[k * n + j] * f;
					}
					e[j] = g;
				}
				f = 0;
				for (let j = 0; j < i; j++) {
					e[j] /= h;
					f += e[j] * d[j];
				}
				const hh = f / (h + h);
				for (let j = 0; j < i; j++) e[j] -= hh * d[j];
				for (let j = 0; j < i; j++) {
					f = d[j];
					g = e[j];
					for (let k = j; k <= i - 1; k++) V[k * n + j] -= f * e[k] + g * d[k];
					d[j] = V[(i - 1) * n + j];
					V[i * n + j] = 0;
				}
			}
			d[i] = h;
		}
		for (let i = 0; i < n - 1; i++) {
			V[(n - 1) * n + i] = V[i * n + i];
			V[i * n + i] = 1;
			const h = d[i + 1];
			if (h !== 0) {
				for (let k = 0; k <= i; k++) d[k] = V[k * n + i + 1] / h;
				for (let j = 0; j <= i; j++) {
					let g = 0;
					for (let k = 0; k <= i; k++) g += V[k * n + i + 1] * V[k * n + j];
					for (let k = 0; k <= i; k++) V[k * n + j] -= g * d[k];
				}
			}
			for (let k = 0; k <= i; k++) V[k * n + i + 1] = 0;
		}
		for (let j = 0; j < n; j++) {
			d[j] = V[(n - 1) * n + j];
			V[(n - 1) * n + j] = 0;
		}
		V[(n - 1) * n + (n - 1)] = 1;
		e[0] = 0;
	}
	/** QL implicito sulla tridiagonale (d, e); ordina autovalori (e autovettori) in modo crescente. */
	function tql2(n, V, d, e, wantVectors) {
		for (let i = 1; i < n; i++) e[i - 1] = e[i];
		e[n - 1] = 0;
		let f = 0;
		let tst1 = 0;
		const eps = Number.EPSILON;
		for (let l = 0; l < n; l++) {
			tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
			let m = l;
			while (m < n) {
				if (Math.abs(e[m]) <= eps * tst1) break;
				m++;
			}
			if (m === n) m = n - 1;
			if (m > l) {
				let iter = 0;
				do {
					if (++iter > MAX_QL_ITERATIONS) throw new Error("eigh: QL non converge");
					let g = d[l];
					let p = (d[l + 1] - g) / (2 * e[l]);
					let r = Math.hypot(p, 1);
					if (p < 0) r = -r;
					d[l] = e[l] / (p + r);
					d[l + 1] = e[l] * (p + r);
					const dl1 = d[l + 1];
					let h = g - d[l];
					for (let i = l + 2; i < n; i++) d[i] -= h;
					f += h;
					p = d[m];
					let c = 1;
					let c2 = c;
					let c3 = c;
					const el1 = e[l + 1];
					let s = 0;
					let s2 = 0;
					for (let i = m - 1; i >= l; i--) {
						c3 = c2;
						c2 = c;
						s2 = s;
						g = c * e[i];
						h = c * p;
						r = Math.hypot(p, e[i]);
						e[i + 1] = s * r;
						s = e[i] / r;
						c = p / r;
						p = c * d[i] - s * g;
						d[i + 1] = h + s * (c * g + s * d[i]);
						if (wantVectors) for (let k = 0; k < n; k++) {
							const row = k * n;
							h = V[row + i + 1];
							V[row + i + 1] = s * V[row + i] + c * h;
							V[row + i] = c * V[row + i] - s * h;
						}
					}
					p = -s * s2 * c3 * el1 * e[l] / dl1;
					e[l] = s * p;
					d[l] = c * p;
				} while (Math.abs(e[l]) > eps * tst1);
			}
			d[l] += f;
			e[l] = 0;
		}
		for (let i = 0; i < n - 1; i++) {
			let k = i;
			let p = d[i];
			for (let j = i + 1; j < n; j++) if (d[j] < p) {
				k = j;
				p = d[j];
			}
			if (k !== i) {
				d[k] = d[i];
				d[i] = p;
				if (wantVectors) for (let j = 0; j < n; j++) {
					const row = j * n;
					const tmp = V[row + i];
					V[row + i] = V[row + k];
					V[row + k] = tmp;
				}
			}
		}
	}
	function checkHermitian(matrix) {
		const { n, re, im } = matrix;
		let scale = 0;
		for (let i = 0; i < n * n; i++) scale = Math.max(scale, Math.abs(re[i]), Math.abs(im[i]));
		const tol = 1e-12 * Math.max(scale, Number.MIN_VALUE);
		for (let i = 0; i < n; i++) {
			if (Math.abs(im[i * n + i]) > tol) throw new Error(`eigh: parte immaginaria non nulla sulla diagonale in (${i}, ${i})`);
			for (let j = i + 1; j < n; j++) {
				const a = i * n + j;
				const b = j * n + i;
				if (Math.abs(re[a] - re[b]) > tol || Math.abs(im[a] + im[b]) > tol) throw new Error(`eigh: matrice non hermitiana in (${i}, ${j})`);
			}
		}
	}
	function eighComplexHermitian(matrix, wantVectors) {
		const n = matrix.n;
		if (matrix.re.length !== n * n || matrix.im.length !== n * n) throw new RangeError("eigh: dati della matrice di lunghezza errata");
		checkHermitian(matrix);
		if (n === 0) return {
			values: /* @__PURE__ */ new Float64Array(0),
			vectors: wantVectors ? {
				n: 0,
				count: 0,
				re: /* @__PURE__ */ new Float64Array(0),
				im: /* @__PURE__ */ new Float64Array(0)
			} : null
		};
		if (n === 1) return {
			values: Float64Array.of(matrix.re[0]),
			vectors: wantVectors ? {
				n: 1,
				count: 1,
				re: Float64Array.of(1),
				im: Float64Array.of(0)
			} : null
		};
		const Ar = Float64Array.from(matrix.re);
		const Ai = Float64Array.from(matrix.im);
		const d = new Float64Array(n);
		const e = new Float64Array(n);
		const uStoreRe = wantVectors ? new Float64Array(n * n) : null;
		const uStoreIm = wantVectors ? new Float64Array(n * n) : null;
		const hStore = wantVectors ? new Float64Array(n) : null;
		const ur = new Float64Array(n);
		const ui = new Float64Array(n);
		const pr = new Float64Array(n);
		const pi = new Float64Array(n);
		for (let i = n - 1; i > 0; i--) {
			const l = i - 1;
			let scale = 0;
			for (let k = 0; k <= l; k++) scale += Math.abs(Ar[k * n + i]) + Math.abs(Ai[k * n + i]);
			if (scale === 0) {
				e[i] = 0;
				continue;
			}
			let h = 0;
			for (let k = 0; k <= l; k++) {
				const vr = Ar[k * n + i] / scale;
				const vi = Ai[k * n + i] / scale;
				ur[k] = vr;
				ui[k] = vi;
				h += vr * vr + vi * vi;
			}
			if (h === 0) {
				e[i] = 0;
				continue;
			}
			const g = Math.sqrt(h);
			const fRe = ur[l];
			const fIm = ui[l];
			const rL = Math.hypot(fRe, fIm);
			let alphaRe;
			let alphaIm;
			if (rL > 0) {
				alphaRe = -g * fRe / rL;
				alphaIm = -g * fIm / rL;
			} else {
				alphaRe = -g;
				alphaIm = 0;
			}
			ur[l] = fRe - alphaRe;
			ui[l] = fIm - alphaIm;
			const hDenom = h + g * rL;
			Ar[i * n + l] = scale * alphaRe;
			Ai[i * n + l] = -scale * alphaIm;
			if (wantVectors && uStoreRe && uStoreIm && hStore) {
				hStore[i] = hDenom;
				const base = i * n;
				for (let k = 0; k <= l; k++) {
					uStoreRe[base + k] = ur[k];
					uStoreIm[base + k] = ui[k];
				}
			}
			for (let r = 0; r <= l; r++) {
				let sumRe = 0;
				let sumIm = 0;
				const rowOff = r * n;
				for (let c = 0; c <= l; c++) {
					const ar = Ar[rowOff + c];
					const ai = Ai[rowOff + c];
					const xr = ur[c];
					const xi = ui[c];
					sumRe += ar * xr - ai * xi;
					sumIm += ar * xi + ai * xr;
				}
				pr[r] = sumRe / hDenom;
				pi[r] = sumIm / hDenom;
			}
			let uDotP = 0;
			for (let k = 0; k <= l; k++) uDotP += ur[k] * pr[k] + ui[k] * pi[k];
			const kScalar = uDotP / (2 * hDenom);
			for (let k = 0; k <= l; k++) {
				pr[k] -= kScalar * ur[k];
				pi[k] -= kScalar * ui[k];
			}
			for (let r = 0; r <= l; r++) {
				const urr = ur[r];
				const uir = ui[r];
				const qrr = pr[r];
				const qir = pi[r];
				const rowOff = r * n;
				for (let c = 0; c <= r; c++) {
					const urc = ur[c];
					const uic = ui[c];
					const qrc = pr[c];
					const qic = pi[c];
					const subRe = urr * qrc + uir * qic + (qrr * urc + qir * uic);
					const subIm = uir * qrc - urr * qic + (qir * urc - qrr * uic);
					const nr = Ar[rowOff + c] - subRe;
					const ni = r === c ? 0 : Ai[rowOff + c] - subIm;
					Ar[rowOff + c] = nr;
					Ai[rowOff + c] = ni;
					if (r !== c) {
						Ar[c * n + r] = nr;
						Ai[c * n + r] = -ni;
					}
				}
			}
		}
		for (let i = 0; i < n; i++) d[i] = Ar[i * n + i];
		const tauRe = wantVectors ? new Float64Array(n) : null;
		const tauIm = wantVectors ? new Float64Array(n) : null;
		if (tauRe && tauIm) tauRe[0] = 1;
		let prevTauRe = 1;
		let prevTauIm = 0;
		for (let i = 1; i < n; i++) {
			const cr = Ar[i * n + (i - 1)];
			const ci = Ai[i * n + (i - 1)];
			const mod = Math.hypot(cr, ci);
			e[i] = mod;
			if (wantVectors && tauRe && tauIm) {
				if (mod > 0) {
					const nr = (cr * prevTauRe - ci * prevTauIm) / mod;
					const ni = (cr * prevTauIm + ci * prevTauRe) / mod;
					tauRe[i] = nr;
					tauIm[i] = ni;
					prevTauRe = nr;
					prevTauIm = ni;
				} else {
					tauRe[i] = 1;
					tauIm[i] = 0;
					prevTauRe = 1;
					prevTauIm = 0;
				}
			}
		}
		const Z = wantVectors ? new Float64Array(n * n) : /* @__PURE__ */ new Float64Array(0);
		if (wantVectors) for (let i = 0; i < n; i++) Z[i * n + i] = 1;
		tql2(n, Z, d, e, wantVectors);
		if (!wantVectors) return {
			values: d,
			vectors: null
		};
		const outRe = new Float64Array(n * n);
		const outIm = new Float64Array(n * n);
		if (tauRe && tauIm) for (let j = 0; j < n; j++) {
			const colOff = j * n;
			for (let i = 0; i < n; i++) {
				const zij = Z[i * n + j];
				outRe[colOff + i] = tauRe[i] * zij;
				outIm[colOff + i] = tauIm[i] * zij;
			}
		}
		if (uStoreRe && uStoreIm && hStore) for (let i = 1; i < n; i++) {
			const hDenom = hStore[i];
			if (hDenom === 0) continue;
			const base = i * n;
			for (let j = 0; j < n; j++) {
				const vecOff = j * n;
				let dotRe = 0;
				let dotIm = 0;
				for (let k = 0; k < i; k++) {
					const ukR = uStoreRe[base + k];
					const ukI = uStoreIm[base + k];
					const wkR = outRe[vecOff + k];
					const wkI = outIm[vecOff + k];
					dotRe += ukR * wkR + ukI * wkI;
					dotIm += ukR * wkI - ukI * wkR;
				}
				const sRe = dotRe / hDenom;
				const sIm = dotIm / hDenom;
				for (let k = 0; k < i; k++) {
					const ukR = uStoreRe[base + k];
					const ukI = uStoreIm[base + k];
					outRe[vecOff + k] -= sRe * ukR - sIm * ukI;
					outIm[vecOff + k] -= sRe * ukI + sIm * ukR;
				}
			}
		}
		return {
			values: d,
			vectors: {
				n,
				count: n,
				re: outRe,
				im: outIm
			}
		};
	}
	// src/renderer/src/physics/bandStructure.ts
	/**
	* Cammino a tratti rettilinei tra punti notevoli (es. L–Γ–X in 3D).
	* `pointsPerSegment` punti per tratto, estremo iniziale incluso; l'ultimo
	* vertice è aggiunto in fondo. I vertici non sono duplicati.
	*/
	function kPathFromVertices(vertices, pointsPerSegment, dimension) {
		if (vertices.length < 2) throw new RangeError("servono almeno due vertici");
		if (!Number.isInteger(pointsPerSegment) || pointsPerSegment < 1) throw new RangeError(`pointsPerSegment non valido: ${pointsPerSegment}`);
		const points = [];
		const labels = [];
		for (let s = 0; s < vertices.length - 1; s++) {
			const from = vertices[s].k;
			const to = vertices[s + 1].k;
			labels.push({
				index: points.length,
				label: vertices[s].label
			});
			for (let i = 0; i < pointsPerSegment; i++) {
				const t = i / pointsPerSegment;
				points.push([
					from[0] + t * (to[0] - from[0]),
					from[1] + t * (to[1] - from[1]),
					from[2] + t * (to[2] - from[2])
				]);
			}
		}
		const last = vertices[vertices.length - 1];
		labels.push({
			index: points.length,
			label: last.label
		});
		points.push([
			last.k[0],
			last.k[1],
			last.k[2]
		]);
		return {
			dimension,
			points,
			distance: cumulativeDistance(points),
			labels
		};
	}
	function cumulativeDistance(points) {
		const distance = new Float64Array(points.length);
		for (let i = 1; i < points.length; i++) {
			const p = points[i];
			const q = points[i - 1];
			distance[i] = distance[i - 1] + Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]);
		}
		return distance;
	}
	2.46 / Math.sqrt(3);
	// src/renderer/src/physics/pseudopotential.ts
	/**
	* Metodo dello pseudopotenziale empirico (EPM) per cristalli fcc a base di due atomi
	* (diamante e zincoblenda) lungo L–Γ–X–W–K–Γ, più curve di modello dello ione
	* schermato, stima dello ione nudo e limite q → 0 di Thomas–Fermi (dispensa P4 §4, §5.4).
	*
	* Unità: lunghezze in Å, vettori d'onda in Å⁻¹, energie in eV; fattori di forma in Ry.
	*/
	/** Vertici adimensionali del percorso standard in unità di 2π/a (L–Γ–X–W–K–Γ). */
	const EPM_PATH_VERTICES_DIMLESS = [
		{
			label: "L",
			k: [
				.5,
				.5,
				.5
			]
		},
		{
			label: "Γ",
			k: [
				0,
				0,
				0
			]
		},
		{
			label: "X",
			k: [
				1,
				0,
				0
			]
		},
		{
			label: "W",
			k: [
				1,
				.5,
				0
			]
		},
		{
			label: "K",
			k: [
				.75,
				.75,
				0
			]
		},
		{
			label: "Γ",
			k: [
				0,
				0,
				0
			]
		}
	];
	/**
	* Tutti i vettori reciproci fcc (h, k, l) con h ≡ k ≡ l (mod 2) in unità di 2π/a
	* e |G|² = h² + k² + l² ≤ gMaxSq. Ordinati per guscio crescente (|G|²).
	*/
	function fccReciprocalVectors(gMaxSq = 21) {
		if (!Number.isFinite(gMaxSq) || gMaxSq < 0) throw new RangeError(`taglio |G|² non valido: ${gMaxSq}`);
		const bound = Math.ceil(Math.sqrt(gMaxSq)) + 1;
		const out = [];
		for (let h = -bound; h <= bound; h++) for (let k = -bound; k <= bound; k++) for (let l = -bound; l <= bound; l++) if ((h & 1) === (k & 1) && (h & 1) === (l & 1)) {
			const gSq = h * h + k * k + l * l;
			if (gSq <= gMaxSq) out.push({
				h,
				k,
				l,
				gSq
			});
		}
		out.sort((a, b) => a.gSq - b.gSq || a.h - b.h || a.k - b.k || a.l - b.l);
		return out;
	}
	/** Percorso L–Γ–X–W–K–Γ in coordinate cartesiane (Å⁻¹) per il passo `a` (Å). */
	function epmBrillouinPath(a, pointsPerSegment = 40) {
		if (!(a > 0) || !Number.isFinite(a)) throw new RangeError(`passo reticolare non valido: ${a}`);
		const scale = 2 * Math.PI / a;
		return kPathFromVertices(EPM_PATH_VERTICES_DIMLESS.map((v) => ({
			label: v.label,
			k: [
				v.k[0] * scale,
				v.k[1] * scale,
				v.k[2] * scale
			]
		})), pointsPerSegment, 3);
	}
	function buildPotentialTemplate(formFactors, gMaxSq) {
		const G = fccReciprocalVectors(gMaxSq);
		const n = G.length;
		const vRe = new Float64Array(n * n);
		const vIm = new Float64Array(n * n);
		const { v3s, v8s, v11s, v3a, v4a, v11a } = formFactors;
		const hasAntisymmetric = Math.abs(v3a) > 0 || Math.abs(v4a) > 0 || Math.abs(v11a) > 0;
		for (let i = 0; i < n; i++) {
			const gi = G[i];
			for (let j = i + 1; j < n; j++) {
				const gj = G[j];
				const dx = gi.h - gj.h;
				const dy = gi.k - gj.k;
				const dz = gi.l - gj.l;
				const q2 = dx * dx + dy * dy + dz * dz;
				let vs = 0;
				if (q2 === 3) vs = v3s;
				else if (q2 === 8) vs = v8s;
				else if (q2 === 11) vs = v11s;
				let va = 0;
				if (hasAntisymmetric) {
					if (q2 === 3) va = v3a;
					else if (q2 === 4) va = v4a;
					else if (q2 === 11) va = v11a;
				}
				if (vs !== 0 || va !== 0) {
					const phase = Math.PI / 4 * (dx + dy + dz);
					const re = vs * Math.cos(phase) * RYDBERG_EV;
					const im = va * Math.sin(phase) * RYDBERG_EV;
					vRe[i * n + j] = re;
					vRe[j * n + i] = re;
					vIm[i * n + j] = im;
					vIm[j * n + i] = -im;
				}
			}
		}
		return {
			planeWaves: n,
			G,
			hasAntisymmetric,
			vRe,
			vIm
		};
	}
	function assembleHamiltonianAt(tpl, a, kCart) {
		const n = tpl.planeWaves;
		const b = 2 * Math.PI / a;
		const kx = kCart[0];
		const ky = kCart[1];
		const kz = kCart[2];
		if (!tpl.hasAntisymmetric) {
			const H = realSymmetricMatrix(n);
			H.data.set(tpl.vRe);
			for (let i = 0; i < n; i++) {
				const g = tpl.G[i];
				const qx = kx + g.h * b;
				const qy = ky + g.k * b;
				const qz = kz + g.l * b;
				H.data[i * n + i] = HBAR2_OVER_2M0 * (qx * qx + qy * qy + qz * qz);
			}
			return H;
		}
		const H = complexHermitianMatrix(n);
		H.re.set(tpl.vRe);
		H.im.set(tpl.vIm);
		for (let i = 0; i < n; i++) {
			const g = tpl.G[i];
			const qx = kx + g.h * b;
			const qy = ky + g.k * b;
			const qz = kz + g.l * b;
			H.re[i * n + i] = HBAR2_OVER_2M0 * (qx * qx + qy * qy + qz * qz);
		}
		return H;
	}
	/**
	* Calcola le prime `numBands` bande dello pseudopotenziale lungo `path` (di default L–Γ–X–W–K–Γ).
	* Usa `vectors: false` su tutti i punti per massime prestazioni interattive.
	*/
	function pseudopotentialBands(params, options = {}, customPath) {
		validateEpmParams(params);
		const gMaxSq = options.gMaxSq ?? 21;
		const pointsPerSegment = options.pointsPerSegment ?? 40;
		const numBands = options.numBands ?? 8;
		const zeroAtValenceTop = options.zeroAtValenceTop ?? true;
		const path = customPath ?? epmBrillouinPath(params.a, pointsPerSegment);
		const tpl = buildPotentialTemplate(params.formFactors, gMaxSq);
		if (tpl.planeWaves < numBands) throw new RangeError(`onde piane (${tpl.planeWaves}) insufficienti per ${numBands} bande`);
		const nPts = path.points.length;
		const energies = Array.from({ length: numBands }, () => new Float64Array(nPts));
		for (let i = 0; i < nPts; i++) {
			const { values } = eigh(assembleHamiltonianAt(tpl, params.a, path.points[i]), { vectors: false });
			for (let b = 0; b < numBands; b++) energies[b][i] = values[b];
		}
		if (zeroAtValenceTop && numBands >= 4) {
			let vbm = -Infinity;
			const vTop = energies[3];
			for (let i = 0; i < nPts; i++) if (vTop[i] > vbm) vbm = vTop[i];
			for (let b = 0; b < numBands; b++) {
				const arr = energies[b];
				for (let i = 0; i < nPts; i++) arr[i] -= vbm;
			}
		}
		return {
			method: "pseudopotential",
			path,
			energies
		};
	}
	/** Estrae VBM, CBM, gap assoluto (diretto/indiretto), posizione lungo ΓX e larghezza di valenza. */
	function analyzeEpmBands(bands, rawBands, planeWaves = 113) {
		if (bands.energies.length < 5) throw new RangeError("servono almeno 5 bande (4 di valenza + 1 di conduzione)");
		const vTop = bands.energies[3];
		const cBot = bands.energies[4];
		const vBot = bands.energies[0];
		const nPts = vTop.length;
		let vbmIndex = 0;
		let vbmEnergy = vTop[0];
		let cbmIndex = 0;
		let cbmEnergy = cBot[0];
		let valenceBottom = vBot[0];
		for (let i = 1; i < nPts; i++) {
			if (vTop[i] > vbmEnergy) {
				vbmEnergy = vTop[i];
				vbmIndex = i;
			}
			if (cBot[i] < cbmEnergy) {
				cbmEnergy = cBot[i];
				cbmIndex = i;
			}
			if (vBot[i] < valenceBottom) valenceBottom = vBot[i];
		}
		const labels = bands.path.labels;
		const iL = labels[0]?.index ?? 0;
		const iG = labels[1]?.index ?? 0;
		const iX = labels[2]?.index ?? Math.min(nPts - 1, 2);
		let segStart = 0;
		let segEnd = nPts - 1;
		for (let s = 0; s < labels.length - 1; s++) if (cbmIndex >= labels[s].index && cbmIndex <= labels[s + 1].index) {
			segStart = labels[s].index;
			segEnd = labels[s + 1].index;
			break;
		}
		const dSeg = bands.path.distance[segEnd] - bands.path.distance[segStart];
		const cbmSegmentFraction = dSeg > 0 ? (bands.path.distance[cbmIndex] - bands.path.distance[segStart]) / dSeg : 0;
		const isDirect = cbmIndex === vbmIndex || Math.hypot(bands.path.points[cbmIndex][0] - bands.path.points[vbmIndex][0], bands.path.points[cbmIndex][1] - bands.path.points[vbmIndex][1], bands.path.points[cbmIndex][2] - bands.path.points[vbmIndex][2]) < 1e-6;
		let cbmDescription = "altro";
		if (cbmIndex === iG) cbmDescription = "Γ";
		else if (cbmIndex === iL) cbmDescription = "L";
		else if (cbmIndex === iX) cbmDescription = "X";
		else if (cbmIndex > iG && cbmIndex < iX) cbmDescription = "ΓX";
		let rawVbmEv = 0;
		if (rawBands && rawBands.energies[3]) {
			rawVbmEv = -Infinity;
			for (let i = 0; i < nPts; i++) if (rawBands.energies[3][i] > rawVbmEv) rawVbmEv = rawBands.energies[3][i];
		}
		return {
			planeWaves,
			vbmEnergy,
			vbmIndex,
			cbmEnergy,
			cbmIndex,
			gap: cbmEnergy - vbmEnergy,
			isDirect,
			cbmDescription,
			cbmSegmentFraction,
			ecGamma: cBot[iG],
			ecX: cBot[iX],
			ecL: cBot[iL],
			valenceBottom,
			valenceWidth: vbmEnergy - valenceBottom,
			rawVbmEv
		};
	}
	function validateEpmParams(params) {
		if (!(params.a > 0) || !Number.isFinite(params.a)) throw new RangeError(`passo reticolare non valido: ${params.a}`);
		const ff = params.formFactors;
		for (const val of [
			ff.v3s,
			ff.v8s,
			ff.v11s,
			ff.v3a,
			ff.v4a,
			ff.v11a
		]) if (!Number.isFinite(val)) throw new RangeError(`fattore di forma non valido: ${val}`);
	}
	// src/renderer/src/physics/phonon3d.ts
	/** Costante di conversione da ħω (meV) a ω (rad·s⁻¹). */
	function mevToOmegaRadS(energyMev) {
		return energyMev / THZ_TO_MEV * 2 * Math.PI * 0xe8d4a51000;
	}
	/** Costante di conversione da ν (THz) a ω (rad·s⁻¹). */
	function thzToOmegaRadS(freqThz) {
		return freqThz * 2 * Math.PI * 0xe8d4a51000;
	}
	amuToKg(26.9815) * mevToOmegaRadS(40) ** 2 / 16;
	3 * amuToKg(12.011) * mevToOmegaRadS(160) ** 2 / 12.8;
	const PBTE_INV_REDUCED_MASS = 1 / amuToKg(207.2) + 1 / amuToKg(127.6);
	thzToOmegaRadS(1.1) ** 2 / (3.12 * PBTE_INV_REDUCED_MASS);
	function buildPermutations(n) {
		const res = [];
		const used = new Array(n).fill(false);
		const cur = new Array(n);
		const bt = (depth) => {
			if (depth === n) {
				res.push([...cur]);
				return;
			}
			for (let i = 0; i < n; i++) {
				if (used[i]) continue;
				used[i] = true;
				cur[depth] = i;
				bt(depth + 1);
				used[i] = false;
			}
		};
		bt(0);
		return res;
	}
	buildPermutations(3);
	buildPermutations(6);
	// src/renderer/src/physics/transport.ts
	/**
	* Modelli di trasporto: gas di elettroni liberi di Drude e di Sommerfeld.
	* Fonte: dispense di C. A. Riva, cap. 3 «Il gas di elettroni liberi»
	* (materiale/trasporto/riferimento-formule.md). TypeScript puro, niente React né DOM.
	*
	* Unità: SI nelle grandezze di trasporto (n in m⁻³, τ in s, campi in V/m e T,
	* velocità in m/s); energie in eV dove indicato dal nome (…Ev).
	*/
	/** (k_B/e)² in V²·K⁻² = W·Ω·K⁻². */
	const KB_OVER_E_SQUARED = (KB_J_K / E_CHARGE_C) ** 2;
	1.5 * KB_OVER_E_SQUARED;
	Math.PI * Math.PI / 3 * KB_OVER_E_SQUARED;
	[
		["cubic", "P"],
		["cubic", "I"],
		["cubic", "F"],
		["tetragonal", "P"],
		["tetragonal", "I"],
		["orthorhombic", "P"],
		["orthorhombic", "I"],
		["orthorhombic", "F"],
		["orthorhombic", "C"],
		["hexagonal", "P"],
		["trigonal", "R"],
		["monoclinic", "P"],
		["monoclinic", "C"],
		["triclinic", "P"]
	].map(([system, centering]) => ({
		id: `${system}-${centering}`,
		system,
		centering
	}));
	// src/renderer/src/physics/structures.ts
	const fccPresets = [
		["Cu", 3.61],
		["Ag", 4.09],
		["Au", 4.08],
		["Al", 4.05],
		["Ni", 3.52],
		["Pb", 4.95],
		["Pt", 3.92],
		["Pd", 3.89],
		["Ir", 3.84],
		["Ca", 5.58],
		[
			"Ne",
			4.43,
			"a 4,2 K"
		],
		[
			"Ar",
			5.26,
			"a 4,2 K"
		],
		[
			"Kr",
			5.72,
			"a 58 K"
		],
		[
			"Xe",
			6.2,
			"a 58 K"
		]
	];
	const bccPresets = [
		["Fe", 2.87],
		["Cr", 2.88],
		["Mo", 3.15],
		["W", 3.16],
		["V", 3.02],
		["Nb", 3.3],
		["Ta", 3.31],
		["Ba", 5.02],
		[
			"Li",
			3.49,
			"a 78 K"
		],
		[
			"Cs",
			6.05,
			"a 78 K"
		],
		[
			"Na",
			4.23,
			"a 5 K"
		],
		[
			"K",
			5.23,
			"a 5 K"
		],
		[
			"Rb",
			5.59,
			"a 5 K"
		]
	];
	const naclPresets = [
		[
			"LiH",
			4.08,
			"Li",
			"H"
		],
		[
			"MgO",
			4.2,
			"Mg",
			"O"
		],
		[
			"MnO",
			4.43,
			"Mn",
			"O"
		],
		[
			"NaCl",
			5.63,
			"Na",
			"Cl"
		],
		[
			"AgBr",
			5.77,
			"Ag",
			"Br"
		],
		[
			"PbS",
			5.92,
			"Pb",
			"S"
		],
		[
			"KCl",
			6.29,
			"K",
			"Cl"
		],
		[
			"KBr",
			6.59,
			"K",
			"Br"
		]
	];
	const csclPresets = [
		[
			"BeCu",
			2.7,
			"Be",
			"Cu"
		],
		[
			"AlNi",
			2.88,
			"Al",
			"Ni"
		],
		[
			"CuZn (ottone β)",
			2.94,
			"Cu",
			"Zn"
		],
		[
			"CuPd",
			2.99,
			"Cu",
			"Pd"
		],
		[
			"AgMg",
			3.28,
			"Ag",
			"Mg"
		],
		[
			"LiHg",
			3.29,
			"Li",
			"Hg"
		],
		[
			"NH₄Cl",
			3.87,
			"NH₄",
			"Cl"
		],
		[
			"TlBr",
			3.97,
			"Tl",
			"Br"
		],
		[
			"CsCl",
			4.11,
			"Cs",
			"Cl"
		],
		[
			"TlI",
			4.2,
			"Tl",
			"I"
		]
	];
	const withNote = (note) => note ? { note } : {};
	[
		...fccPresets.map(([m, a, note]) => ({
			material: m,
			structure: "fcc",
			a,
			species: [m],
			...withNote(note),
			source: "r. 876–878"
		})),
		...bccPresets.map(([m, a, note]) => ({
			material: m,
			structure: "bcc",
			a,
			species: [m],
			...withNote(note),
			source: "r. 878–880"
		})),
		...naclPresets.map(([m, a, s1, s2]) => ({
			material: m,
			structure: "nacl",
			a,
			species: [s1, s2],
			source: "tabella r. 1027–1030"
		})),
		...csclPresets.map(([m, a, s1, s2]) => ({
			material: m,
			structure: "cscl",
			a,
			species: [s1, s2],
			source: "tabella r. 1059–1063"
		}))
	];
	// src/renderer/src/physics/diffraction.ts
	/**
	* Raggi X e sonde, legge di Bragg, Laue ed Ewald in 2D, somma reticolare,
	* fattore di struttura e di forma, diffrattogramma di polvere e indicizzazione.
	*
	* Fonte unica: materiale/struttura-cristallina/dispensa.tex (§12–§14; righe citate).
	* TypeScript puro. Unità: Å, Å⁻¹, keV ed eV; angoli in radianti (θ di Bragg dai
	* piani; 2θ angolo tra fascio incidente e diffratto, r. 1672–1673).
	*
	* ─────────────────────────────────────────────────────────────────────────────
	* API PER GLI AUTORI DELLE SEZIONI
	* ─────────────────────────────────────────────────────────────────────────────
	* Sonde e tubo
	*   photonWavelength(E_keV), photonEnergyKeV(λ), neutronWavelength(E_eV),
	*   electronWavelength(E_eV, relativistic = true)
	*   xrayTubeMinWavelength(V_kV) = hc/eV, moseleyKalphaEnergyKeV(Z) = 10,2 eV·(Z−1)²
	*   ANODES.Cu / ANODES.Mo: righe Kα1, Kα2, Kβ (λ, energia, intensità 100:50:20), soglia K
	*   characteristicLinesPresent(anode, V_kV)   righe solo sopra la soglia K (Cu 8,98 keV)
	* Bragg
	*   braggAngle(d, λ, n) → θ | null, braggOrders(d, λ), reflectionIndices(hkl, n) = (nh nk nl)
	*   twoThetaFromD(d, λ), dFromTwoTheta(2θ, λ), waveNumber(λ) = 2π/λ
	* Laue ed Ewald 2D (k termina in O, cerchio di raggio 2π/λ centrato nella coda di k)
	*   ewald2D({ recip, lambda, incidentAngle, crystalRotation?, tolerance? })
	*     tolleranza di default ewaldDefaultTolerance(recip, λ) = η·Ω_rec/(4πk), con η = EWALD_EXPECTED_REFLECTIONS
	*     = 0,25 riflessi attesi per un'orientazione a caso, a ogni λ: con cristallo fermo di solito non
	*     c'è nessun riflesso (r. 2266–2267, 2293–2294, 2392–2393)
	*   laue2D({ recip, lambdaMin, lambdaMax, incidentAngle, crystalRotation? })
	*   powderRings2D(recip, λ)       anelli |G| ≤ 4π/λ con 2θ
	*   laueResidual2D(k, G) = 2k·G + G²
	* Somma reticolare: latticeSum1D(N, Ka) = sin²(NKa/2)/sin²(Ka/2), N² al picco
	* Fattore di struttura (segno della dispensa, e^{−iG·r}, r. 2486)
	*   structureFactor(sites, hkl) → { re, im, abs2, phasors, path }  (path = fasori testa-coda)
	*   structureFactorOf(structure, hkl, formFactors?)
	*   reflectionStatus(structure, hkl) → 'allowed' | 'weak' | 'extinct'
	*     'weak' = |S|² ∝ (f_A − f_B)², nullo solo se i fattori di forma sono uguali (non vuol dire
	*     «debole»: nel CsCl questi riflessi si vedono tutti, r. 2633–2635)
	*   isLatticeExtinction(structure, hkl)   estinto già dalla centratura (es. (100) nel FCC)
	* Fattore di forma
	*   gFromSinThetaOverLambda(s) = 4πs, sinThetaOverLambdaFromG(G)
	*   hydrogenFormFactor(G) = 16/(4 + G²a₀²)²
	*   ALUMINUM_FORM_FACTOR (fromFigure: true), aluminumFormFactor(s) → f | null fuori da [0; 0,8]
	*   FormFactorSpec: per specie un numero o una funzione di sinθ/λ che può restituire null
	*   (fuori dai dati); structureFactorOf lancia RangeError se un f è null
	* Polvere
	*   powderPattern(structure, { lambda, formFactors?, include?, outOfFigure? }) → PowderPeak[]
	*     intensity = Σ|S|² × molteplicità, con f costante o f(sinθ/λ) se data; niente fattori
	*     geometrici (Lorentz-polarizzazione, r. 2892–2893). I picchi dove un f è null (Al oltre
	*     0,8 Å⁻¹, per esempio con il Mo) sono esclusi (default) o marcati outOfFigure: mai NaN
	*   powderPatternLines(structure, lines, opts)   più righe (Kα1 + Kβ…), intensità × peso della riga
	*   POWDER_PRESETS: Si, Al, W, NaCl, KCl, CsCl, CsI, Mg, KBr, GaAs
	* Indicizzazione cubica
	*   cubicAllowedN(kind, Nmax), cubicHklForN(N), sin2ThetaCubic(λ, a, N), twoThetaCubic(λ, a, N),
	*   latticeConstantFromPeak(λ, N, θ), indexCubicPattern(2θ[], λ),
	*   relativeSpacingError(θ, Δθ) = −cotθ Δθ, latticeConstantError(a, θ, Δ2θ)
	* ─────────────────────────────────────────────────────────────────────────────
	*/
	const line = (id, lambda, relativeIntensity) => ({
		id,
		lambda,
		energyKeV: HC_KEV_ANG / lambda,
		relativeIntensity
	});
	line("Ka1", 1.5406, 100), line("Ka2", 1.54439, 50), line("Kb", 1.39222, 20), line("Ka1", .7093, 100), line("Ka2", .71359, 50), line("Kb", .63229, 20);
	// src/renderer/src/sections/real-bands/epmWorker.ts
	/**
	* Web Worker per il calcolo completo EPM (113 onde piane × 201 punti) fuori dal
	* thread principale: in JS puro ~0,8–1,0 s restano così impercettibili in UI.
	*/
	self.onmessage = (ev) => {
		const { id, a, formFactors, gMaxSq, pointsPerSegment, numBands } = ev.data;
		const t0 = performance.now();
		const raw = pseudopotentialBands({
			a,
			formFactors
		}, {
			gMaxSq,
			pointsPerSegment,
			numBands,
			zeroAtValenceTop: false
		});
		let vbm = -Infinity;
		for (let i = 0; i < raw.energies[3].length; i++) if (raw.energies[3][i] > vbm) vbm = raw.energies[3][i];
		const shiftedEnergies = raw.energies.map((band) => {
			const out = new Float64Array(band.length);
			for (let i = 0; i < band.length; i++) out[i] = band[i] - vbm;
			return out;
		});
		const nPw = fccReciprocalVectors(gMaxSq).length;
		const summary = analyzeEpmBands({
			method: "pseudopotential",
			path: raw.path,
			energies: shiftedEnergies
		}, raw, nPw);
		const elapsedMs = performance.now() - t0;
		const res = {
			id,
			path: raw.path,
			energies: shiftedEnergies,
			summary,
			elapsedMs
		};
		self.postMessage(res);
	};
})();
