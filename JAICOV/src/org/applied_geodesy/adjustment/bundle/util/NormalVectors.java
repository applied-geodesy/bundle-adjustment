/***********************************************************************
* Copyright by Michael Loesler, https://software.applied-geodesy.org   *
*                                                                      *
* This program is free software; you can redistribute it and/or modify *
* it under the terms of the GNU General Public License as published by *
* the Free Software Foundation; either version 3 of the License, or    *
* at your option any later version.                                    *
*                                                                      *
* This program is distributed in the hope that it will be useful,      *
* but WITHOUT ANY WARRANTY; without even the implied warranty of       *
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        *
* GNU General Public License for more details.                         *
*                                                                      *
* You should have received a copy of the GNU General Public License    *
* along with this program; if not, see <http://www.gnu.org/licenses/>  *
* or write to the                                                      *
* Free Software Foundation, Inc.,                                      *
* 59 Temple Place - Suite 330, Boston, MA  02111-1307, USA.            *
*                                                                      *
***********************************************************************/

package org.applied_geodesy.adjustment.bundle.util;

import java.util.ArrayList;
import java.util.Arrays;

import org.applied_geodesy.adjustment.Constant;
import org.applied_geodesy.adjustment.MathExtension;

import no.uib.cipr.matrix.DenseVector;
import no.uib.cipr.matrix.Matrix;
import no.uib.cipr.matrix.NotConvergedException;
import no.uib.cipr.matrix.UpperSymmPackMatrix;
import no.uib.cipr.matrix.Vector;

class NormalVectors {
	private ArrayList<Vector> N;
	private ArrayList<Vector> M;
	
	NormalVectors(int allocate) {
		this.N = new ArrayList<Vector>(allocate);
		this.M = new ArrayList<Vector>(allocate);
	}
	
	void add(Vector[] n) {
		if (n == null || n.length < 2 || n[0] == null || n[1] == null)
			return;

		this.N.add(n[0]);
		this.M.add(n[1]);
	}
	
	int size() {
		return this.N.size();
	}
	
	boolean isEmpty() {
		return this.N.isEmpty();
	}
	
	Vector getNormal() throws IllegalArgumentException, NotConvergedException {
		int length = this.N.size();
		
		double scoreN[] = new double[length];
		double scoreM[] = new double[length];
		
		for (int i = 0; i < length; i++) {
			Vector ni = this.N.get(i);
			Vector mi = this.M.get(i);
			
			for (int j = i+1; j < length; j++) {
				Vector nj = this.N.get(j);	
				Vector mj = this.M.get(j);
				
				double dotNiNj = Math.abs(ni.dot(nj));
				double dotNiMj = Math.abs(ni.dot(mj));
				
				double dotMiNj = Math.abs(mi.dot(nj));
				double dotMiMj = Math.abs(mi.dot(mj));
				
				if (dotNiNj > dotNiMj && dotNiNj > dotMiNj && dotNiNj > dotMiMj) {
					scoreN[i] += dotNiNj;
					scoreN[j] += dotNiNj;
				}
				else if (dotNiMj > dotMiNj && dotNiMj > dotMiMj) {
					scoreN[i] += dotNiMj;
					scoreM[j] += dotNiMj;
				}
				else if (dotMiNj > dotMiMj) {
					scoreM[i] += dotMiNj;
					scoreN[j] += dotMiNj;
				}
				else  {
					scoreM[i] += dotMiMj;
					scoreM[j] += dotMiMj;
				}
			}
		}
		
		double maxN = 0;
		int idxMaxN = 0;
		double maxM = 0;
		int idxMaxM = 0;
		for (int i = 0; i < length; i++) {
			if (scoreN[i] > maxN) {
				maxN = scoreN[i];
				idxMaxN = i;
			}
			if (scoreM[i] > maxM) {
				maxM = scoreM[i];
				idxMaxM = i;
			}
		}
		scoreN = null;
		scoreM = null;
		
		Vector ref = (maxN > maxM) ? this.N.get(idxMaxN) : this.M.get(idxMaxM);
		
		double dots[] = new double[length];
		for (int i = 0; i < length; i++) {
			Vector ni = this.N.get(i);
			Vector mi = this.M.get(i);
			
			double dotRefNi = Math.abs(ref.dot(ni));
			double dotRefMi = Math.abs(ref.dot(mi));

			dots[i] = (dotRefNi > dotRefMi) ? Math.abs(dotRefNi - 1.0) : Math.abs(dotRefMi - 1.0); 
		}
		Arrays.sort(dots);
		double mad = dots[(length-1) / 2];	
		double treshold = Math.max(1-Math.cos(0.15*Constant.RHO_DEG2RAD), 5*1.4826*mad);
		
		int positiveSignumCnt = 0;
		ArrayList<Vector> candidates = new ArrayList<Vector>();
		
		for (int i = 0; i < length; i++) {
			Vector ni = this.N.get(i);
			Vector mi = this.M.get(i);
			
			double dotRefNi = ref.dot(ni);
			double dotRefMi = ref.dot(mi);
			
			if (Math.abs(dotRefNi - 1.0) < treshold && Math.abs(dotRefNi) > Math.abs(dotRefMi)) {
				candidates.add(ni);
				if (dotRefNi > 0)
					positiveSignumCnt++;
				
			}
			else if (Math.abs(dotRefMi - 1.0) < treshold) {
				candidates.add(mi);
				if (dotRefMi > 0)
					positiveSignumCnt++;
			}			
		}
		
		// reference seems to have wrong sign
		double signum = positiveSignumCnt > candidates.size() / 2.0 ? 1.0 : -1.0;
		ref.scale(signum);
		
		UpperSymmPackMatrix M = new UpperSymmPackMatrix(3);

		for (Vector v : candidates) {
		    for (int i = 0; i < 3; i++) {
		        for (int j = i; j < 3; j++) {
		            M.add(i, j, v.get(i) * v.get(j));
		        }
		    }
		}
		
		// eigenvector w.r.t. largest (two eigenvalues are zero)
		Matrix[] eigenDecomp = MathExtension.eig(M, 3, 1, 3, true);

		Matrix eigVal = eigenDecomp[0];
		Matrix eigVec = eigenDecomp[1];
		
		double maxEig = 0;
		int maxEigIdx = 0;
		
		for (int i = 0; i < 3; i++) {
			if (Math.abs(eigVal.get(i, i)) > maxEig) {
				maxEig = Math.abs(eigVal.get(i, i));
				maxEigIdx = i;
			}
		}
		
		Vector normal = new DenseVector(3);
		for (int i = 0; i < 3; i++)
			normal.set(i, eigVec.get(i, maxEigIdx));
		
		// check signum w.r.t. reference
		if (ref.dot(normal) < 0)
			normal.scale(-1);

		return normal;
	}
}
