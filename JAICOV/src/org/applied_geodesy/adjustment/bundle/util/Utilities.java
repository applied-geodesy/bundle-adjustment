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

import java.util.Map;

import org.applied_geodesy.adjustment.MathExtension;
import org.applied_geodesy.adjustment.MathExtension.EulerAngleConventionType;
import org.applied_geodesy.adjustment.bundle.CircularTarget;
import org.applied_geodesy.adjustment.bundle.ObjectCoordinate;
import org.applied_geodesy.adjustment.bundle.camera.Camera;
import org.applied_geodesy.adjustment.bundle.camera.Image;
import org.applied_geodesy.adjustment.bundle.camera.ImageCoordinate;
import org.applied_geodesy.adjustment.bundle.camera.orientation.ExteriorOrientation;
import org.applied_geodesy.adjustment.bundle.camera.orientation.InteriorOrientation;
import org.applied_geodesy.adjustment.bundle.orientation.Orientation;
import org.applied_geodesy.adjustment.bundle.orientation.Orientation.TYPE;
import org.applied_geodesy.adjustment.bundle.parameter.ParameterType;

import no.uib.cipr.matrix.DenseMatrix;
import no.uib.cipr.matrix.DenseVector;
import no.uib.cipr.matrix.Matrix;
import no.uib.cipr.matrix.NotConvergedException;
import no.uib.cipr.matrix.SVD;
import no.uib.cipr.matrix.SymmPackEVD;
import no.uib.cipr.matrix.UpperSymmPackMatrix;
import no.uib.cipr.matrix.Vector;

public class Utilities {
	public static enum DISPERSION_TYPE {UNSCALED, SCALED, HELMERT, WERKMEISTER}; 
	
	private Utilities() { }
	
	
	public static Vector deriveCameraFrameBasedMarkerNormalFromProjectedEllipse(ObjectCoordinate objectCoordinate) throws IllegalArgumentException, NotConvergedException  {
		NormalVectors vectors = new NormalVectors(objectCoordinate.numberOfImages());
		
		for (Image image : objectCoordinate) {
			Camera camera = image.getReference();
			InteriorOrientation interiorOrientation = camera.getInteriorOrientation();
			
			double c  = interiorOrientation.getPrincipleDistance().getValue();
			double x0 = interiorOrientation.getPrinciplePointX().getValue();
			double y0 = interiorOrientation.getPrinciplePointY().getValue();
			
			Matrix K = new DenseMatrix(
				new double [][] {
					{-c,  0,  x0},
					{ 0, -c,  y0},
					{ 0,  0, 1.0},
				}
			);
			
			ExteriorOrientation exteriorOrientation = image.getExteriorOrientation();
			Matrix R = new DenseMatrix(exteriorOrientation.getRotationMatrix());
			Vector O = new DenseVector(
				new double[] {
					exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_X).getValue(),
					exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_Y).getValue(),
					exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_Z).getValue()
				}
			);
			
			ImageCoordinate imageCoordinate = image.get(objectCoordinate);
			Vector[] normalVectors;
			try {
				UpperSymmPackMatrix Q = getConicSectionMatrix(imageCoordinate);
				normalVectors = deriveCameraFrameBasedMarkerNormalFromProjectedEllipse(K, Q);
				Q = null;
			} catch (IllegalArgumentException | ArithmeticException | NotConvergedException e) {
				e.printStackTrace();
				continue;
			}
			// Normalenvektoren im Camera-Frame werden durch Multiplikation mit R in Object-Frame transformiert
			for (Vector normalVector : normalVectors) {
				if (normalVector != null) {
					// Transformation des Normalenvektors n = V*m in Objektraum via R, n_global = R*V*n_local
					Vector normWorld = new DenseVector(normalVector.size());
					R.mult(normalVector, normWorld);
					// Kameraposition hinter Markenebene --> tausche Orientierung
					if (normWorld.dot(O) < 0)
						normWorld.scale(-1.0);
					normalVector.set(normWorld);
				}
			}
			vectors.add(normalVectors);
		}

		if (!vectors.isEmpty()) 
			return vectors.getNormal();
		
		return null;
	}
	
	private static Vector[] deriveCameraFrameBasedMarkerNormalFromProjectedEllipse(Matrix K, UpperSymmPackMatrix Q) throws IllegalArgumentException, ArithmeticException, NotConvergedException {
		// C = K' * Q * K --> Q
		Matrix QK = new DenseMatrix(3,3);
		Q.mult(K, QK);
		K.transAmult(QK, Q);
		QK = null;
		
		// Eigenwertzerlegung der Kegelmatrix
		Matrix[] eigenDecomp = MathExtension.eig(Q, 3, 1, 3, true);

		Matrix eigVal = eigenDecomp[0];
		Matrix eigVec = eigenDecomp[1];
		
		// Tasuche Reihenfolge, sodass l1 > l2 > l3 und Vorzeichen sicher +, +, - ist
		int numNegativeEigVal = 0;
		for (int i = 0; i < eigVal.numRows(); i++) 
			numNegativeEigVal += eigVal.get(i, i) < 0 ? 1 : 0;
		
		int signum = numNegativeEigVal > 1 ? -1 : 1;
				
		// Vorzeichenkorrektur und absteigende Sortierung
		double l1 = signum * eigVal.get(2,2);
		double l2 = signum * eigVal.get(1,1);
		double l3 = signum * eigVal.get(0,0);
		
		// Normalenvektor (normiert) im lokalen Kamerasystem (zwei Loesungen)
	    // Bedingung für Kreisschnitt: n' = [sqrt((l1-l2)/(l1-l3)), 0, +/-sqrt((l2-l3)/(l1-l3))]
	    double nx_local = Math.sqrt((l1 - l2) / (l1 - l3));
	    double nz_local = Math.sqrt((l2 - l3) / (l1 - l3));
	    
	    if (!Double.isFinite(nx_local) || !Double.isFinite(nz_local)) // --> (Math.abs(l1 - l3) == 0) 
            throw new ArithmeticException("Error, eigenvalues result to non-finite solution e.g. (l1 - l3) == 0; l1 " + l1 + ", l2 = " + l2 + ", l3 = " + l3);

	    Vector n1 = new DenseVector(3);
	    Vector n2 = new DenseVector(3);
	    
	    double norm1 = 0;
	    double norm2 = 0;
	    for (int i = 0; i < eigVal.numRows(); i++) {
	    	double el1 = nx_local * eigVec.get(i, 2) + nz_local * eigVec.get(i, 0);
	    	double el2 = nx_local * eigVec.get(i, 2) - nz_local * eigVec.get(i, 0);
	    	
	    	n1.set(i, el1);
	    	n2.set(i, el2);
	    	
	    	norm1 += el1*el1;
	    	norm2 += el2*el2;
	    }
	    
	    if (norm1 > 0)
	    	n1.scale(1.0 / norm1);
	    else
	    	n1 = null;
	    if (norm2 > 0)
	    	n2.scale(1.0 / norm2);
	    else
	    	n2 = null;
	    
	    return new Vector[] {n1, n2};
	}
		
	private static UpperSymmPackMatrix getConicSectionMatrix(ImageCoordinate imageCoordinate) {
		double x0 = imageCoordinate.getX().getValue();
		double y0 = imageCoordinate.getY().getValue();
		
		double rho   = imageCoordinate.getCorrelationCoefficientXY();
		double varx  = imageCoordinate.getX().getVariance();
		double vary  = imageCoordinate.getY().getVariance();

		double var = 0.5*(varx + vary);
		varx /= var;
		vary /= var;

		// Kovarianz
		double covar = rho * Math.sqrt(varx * vary);
		
		// Determinante der 2x2-Kovarianzmatrix
		double det = varx * vary - covar * covar;

		// Direkte Elemente der inversen Kovarianzmatrix
		double A =  vary / det;
		double B =  varx / det;
		double C = -2.0 * covar / det; // da Q(0,1) = C/2 = -covar * invDet

		// Translation ins Zentrum (x0, y0)
		double D = -2.0 * (A * x0 + 0.5 * C * y0);
		double E = -2.0 * (0.5 * C * x0 + B * y0);
		double F = A * x0 * x0 + B * y0 * y0 + C * x0 * y0 - 1.0;
		
		UpperSymmPackMatrix Q = new UpperSymmPackMatrix(3);
		Q.set(0,0,     A);
		Q.set(0,1, 0.5*C);
		Q.set(0,2, 0.5*D);
		
		Q.set(1,1,     B);
		Q.set(1,2, 0.5*E);
		
		Q.set(2,2,     F);
		
		return Q;
	}
	
	
	public static void setImageCoordinateDispersion(ObjectCoordinate objectCoordinate, double sigma0, DISPERSION_TYPE type, boolean eccentricityCorrection) throws NotConvergedException {
		CircularTarget circularTarget = objectCoordinate.getCircularTarget();
		if (circularTarget == null)
			throw new NullPointerException("Error, circular target is undefined.");
		
		Matrix N = new DenseMatrix(
			new double[][] {
				{circularTarget.getNormalX()},
				{circularTarget.getNormalY()},
				{circularTarget.getNormalZ()}
			}
		);

		SVD uwv = SVD.factorize(N);
		Matrix U  = uwv.getU(); // sorted s(i) > s(i+1)

		// Orthogonalbasis der Markenebene
		Vector u = new DenseVector(3);
		Vector v = new DenseVector(3);
		for (int row = 0; row < 3; row++) {
			u.set(row, U.get(row,  1));
			v.set(row, U.get(row,  2));
		}
		
		for (Image image : objectCoordinate) {
			Camera camera = image.getReference();
			InteriorOrientation interiorOrientation = camera.getInteriorOrientation();
			ExteriorOrientation exteriorOrientation = image.getExteriorOrientation();
			ImageCoordinate imageCoordinate = image.get(objectCoordinate);
			
			Ellipse ellipse = getProjectedEllipseParameter(interiorOrientation, exteriorOrientation, objectCoordinate, u, v);
			
			double major = ellipse.getMajor();
			double minor = ellipse.getMinor();
			double phi   = ellipse.getAngle();
			
			double cosPhi = Math.cos(phi);
			double sinPhi = Math.sin(phi);
			
			double scale;
			switch (type) {
			case SCALED:
				scale = sigma0*sigma0;
				break;
			case HELMERT:
				/** SQRT(sigma0^2 + sigma0^2) == trace(Dis) **/
				scale =  2.0 * sigma0*sigma0 / (major*major + minor*minor); 
				break;
			case WERKMEISTER:
				/** sigma0^4 == det(Dis) **/
				scale =  sigma0*sigma0 / (major * minor);
				break;
			case UNSCALED:
			default:
				scale = 1.0;
				break;
			}

		    // Eigenwerte und -vektoren liefern Q = R*LAM*R'
			double qxx = major*major*cosPhi*cosPhi + minor*minor*sinPhi*sinPhi;
			double qxy = major*major*cosPhi*sinPhi - minor*minor*cosPhi*sinPhi;
			double qyy = major*major*sinPhi*sinPhi + minor*minor*cosPhi*cosPhi;

			imageCoordinate.setCorrelationCoefficientXY(qxy / Math.sqrt(qxx * qyy));
			imageCoordinate.getX().setVariance(scale * qxx);
			imageCoordinate.getY().setVariance(scale * qyy);
			
			if (eccentricityCorrection) {
				imageCoordinate.getX().addValue(ellipse.getEccentricityX()); // xe = xe0 + eccx
				imageCoordinate.getY().addValue(ellipse.getEccentricityY()); // ye = ye0 + eccy
			}
		}
	}
	
	private static Ellipse getProjectedEllipseParameter(InteriorOrientation interiorOrientation, ExteriorOrientation exteriorOrientation, ObjectCoordinate objectCoordinate, Vector u, Vector v) throws NotConvergedException {
		double ck = interiorOrientation.getPrincipleDistance().getValue();

		Matrix R  = new DenseMatrix(exteriorOrientation.getRotationMatrix());
		Vector r1 = new DenseVector(3);
		Vector r2 = new DenseVector(3);
		Vector r3 = new DenseVector(3);
		
		// Spaltenvektoren von R
		for (int row = 0; row < 3; row++) {
			r1.set(row, R.get(row,  0));
			r2.set(row, R.get(row,  1));
			r3.set(row, R.get(row,  2));
		}
		
		Vector MC = new DenseVector(
			new double[] {
					objectCoordinate.getX().getValue() - exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_X).getValue(),
					objectCoordinate.getY().getValue() - exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_Y).getValue(),
					objectCoordinate.getZ().getValue() - exteriorOrientation.get(ParameterType.CAMERA_COORDINATE_Z).getValue()
			}
		);
		
		double radius = objectCoordinate.getCircularTarget().getRadius();
		
		double dotR1V  = r1.dot(v);
		double dotR1U  = r1.dot(u);
		double dotR1MC = r1.dot(MC);
		
		double dotR2V  = r2.dot(v);
		double dotR2U  = r2.dot(u);
		double dotR2MC = r2.dot(MC);
		
		double dotR3V  = r3.dot(v);
		double dotR3U  = r3.dot(u);
		double dotR3MC = r3.dot(MC);
		
		double m1  = dotR3V * dotR2U - dotR3U * dotR2V; // Eq (17)
		double m2  = dotR1V * dotR3U - dotR1U * dotR3V;
		double m3  = dotR1V * dotR2U - dotR1U * dotR2V;
		
		double n11 = dotR3U * dotR2MC - dotR2U * dotR3MC;
		double n12 = dotR1U * dotR3MC - dotR3U * dotR1MC;
		double n13 = dotR1U * dotR2MC - dotR2U * dotR1MC;
		
		double n21 = dotR2V * dotR3MC - dotR3V * dotR2MC;
		double n22 = dotR3V * dotR1MC - dotR1V * dotR3MC;
		double n23 = dotR2V * dotR1MC - dotR1V * dotR2MC;
		
		double radius2 = radius*radius;
		double d = ck*ck * (n13*n13 + n23*n23 - radius2*m3*m3);
		
		// Implicit ellipse a*x*x + b*x*y + c*y*y + d*x + e*y -1 == 0; Eq (16)
		double A = (radius2 * m1*m1 - n11*n11 - n21*n21) * 1.0 / d;
		double B = (radius2 * m1*m2 - n11*n12 - n21*n22) * 2.0 / d;
		double C = (radius2 * m2*m2 - n12*n12 - n22*n22) * 1.0 / d;
		double D = (radius2 * m1*m3 - n11*n13 - n21*n23) * 2.0 * ck / d;
		double E = (radius2 * m2*m3 - n12*n13 - n22*n23) * 2.0 * ck / d;
		       
		// Explicit ellipse Eqn (21)-(23)
		double xe = (B*E - 2.0*C*D) / (4.0*A*C - B*B);
	    double ye = (B*D - 2.0*A*E) / (4.0*A*C - B*B);

	    double phi = 0.5 * Math.atan2(B, A-C);
	    double cosPhi = Math.cos(phi);
	    double sinPhi = Math.sin(phi);
	    
	    double major = Math.sqrt((1.0 - 0.5*D*xe - 0.5*E*ye) / (C*cosPhi*cosPhi - B*sinPhi*cosPhi + A*sinPhi*sinPhi));
	    double minor = Math.sqrt((1.0 - 0.5*D*xe - 0.5*E*ye) / (A*cosPhi*cosPhi + B*sinPhi*cosPhi + C*sinPhi*sinPhi));
	    
	    if (minor > major) {
	    	double tmp = major;
	    	major = minor;
	    	minor = tmp;
	    }
	    else {
	    	phi = 0.5 * Math.PI + phi;
	    }
	    
	    // Dot/center radius == 0
	    d = ck*ck * (n13*n13 + n23*n23);
		A = (- n11*n11 - n21*n21) * 1.0 / d;
		B = (- n11*n12 - n21*n22) * 2.0 / d;
		C = (- n12*n12 - n22*n22) * 1.0 / d;
		D = (- n11*n13 - n21*n23) * 2.0 * ck / d;
		E = (- n12*n13 - n22*n23) * 2.0 * ck / d;
	    double xd = (B*E - 2.0*C*D) / (4.0*A*C - B*B);
	    double yd = (B*D - 2.0*A*E) / (4.0*A*C - B*B);
	    
	    double eccx = xd - xe; // Correction terms of ellipse center due to projection
	    double eccy = yd - ye; // xe = xe0 + eccx  and  ye = ye0 + eccy
	    
	    return new Ellipse(major, minor, phi, eccx, eccy);
	}
	
	
	public static Orientation getRigidBodyOrientation(Map<String, ObjectCoordinate> src, Map<String, ObjectCoordinate> trg) throws IllegalArgumentException, NotConvergedException {	
		int dim = 3;
		
		double x0 = 0, y0 = 0, z0 = 0;
		double X0 = 0, Y0 = 0, Z0 = 0;
		int nop = 0;
		for (ObjectCoordinate pointTrg : trg.values()) {
			if (!src.containsKey(pointTrg.getName()))
				continue;
			
			ObjectCoordinate pointSrc = src.get(pointTrg.getName());
			
			x0 += pointSrc.getX().getValue();
			y0 += pointSrc.getY().getValue();
			z0 += pointSrc.getZ().getValue();
			
			X0 += pointTrg.getX().getValue();
			Y0 += pointTrg.getY().getValue();
			Z0 += pointTrg.getZ().getValue();
			
			nop++;
		}
		
		if (nop <= 0)
			throw new IllegalArgumentException("Error, the number of points is zero.");
		
		x0 /= nop;
		y0 /= nop;
		z0 /= nop;
		
		X0 /= nop;
		Y0 /= nop;
		Z0 /= nop;
		
		DenseMatrix S = new DenseMatrix(3,3);
		
		for (ObjectCoordinate pointTrg : trg.values()) {
			if (!src.containsKey(pointTrg.getName()))
				continue;
			
			ObjectCoordinate pointSrc = src.get(pointTrg.getName());
			
			double xk = pointSrc.getX().getValue();
			double yk = pointSrc.getY().getValue();
			double zk = pointSrc.getZ().getValue();
			
			double Xk = pointTrg.getX().getValue();
			double Yk = pointTrg.getY().getValue();
			double Zk = pointTrg.getZ().getValue();
			
			for (int i = 0; i < dim; i++) {
				double ds = 0;
				
				if (i==0)
					ds = xk - x0; 
				else if (i==1)
					ds = yk - y0;
				else 
					ds = zk - z0;
				
				for (int j = 0; j < dim; j++) {
					double dt = 0;
					
					if (j==0)
						dt = Xk - X0; 
					else if (j==1)
						dt = Yk - Y0;
					else 
						dt = Zk - Z0;
					
					S.add(i,j, ds * dt);
				}
			}			
		}
		
		UpperSymmPackMatrix N = new UpperSymmPackMatrix(4);
		N.set(0,0, S.get(0,0)+S.get(1,1)+S.get(2,2));
		N.set(0,1, S.get(1,2)-S.get(2,1));
		N.set(0,2, S.get(2,0)-S.get(0,2));
		N.set(0,3, S.get(0,1)-S.get(1,0));
		
		//N.set(1,0, S.get(1,2)-S.get(2,1));
		N.set(1,1, S.get(0,0)-S.get(1,1)-S.get(2,2));
		N.set(1,2, S.get(0,1)+S.get(1,0));
		N.set(1,3, S.get(2,0)+S.get(0,2));
		
		//N.set(2,0, S.get(2,0)-S.get(0,2));
		//N.set(2,1, S.get(0,1)+S.get(1,0));
		N.set(2,2,-S.get(0,0)+S.get(1,1)-S.get(2,2));
		N.set(2,3, S.get(1,2)+S.get(2,1));
		
		//N.set(3,0, S.get(0,1)-S.get(1,0));
		//N.set(3,1, S.get(2,0)+S.get(0,2));
		//N.set(3,2, S.get(1,2)+S.get(2,1));
		N.set(3,3,-S.get(0,0)-S.get(1,1)+S.get(2,2));
		
		SymmPackEVD evd = new SymmPackEVD(4, true, true);
		evd.factor(N);
		
		Matrix eigVec = evd.getEigenvectors();
		double eigVal[] = evd.getEigenvalues();
		
		int indexMaxEigVal = 0;
		double maxEigVal = eigVal[indexMaxEigVal];
		for (int i=indexMaxEigVal+1; i<eigVal.length; i++) {
			if (maxEigVal < eigVal[i]) {
				maxEigVal = eigVal[i];
				indexMaxEigVal = i;
			}
		}
		
		double q0 = eigVec.get(0, indexMaxEigVal);
		double q1 = eigVec.get(1, indexMaxEigVal);
		double q2 = eigVec.get(2, indexMaxEigVal);
		double q3 = eigVec.get(3, indexMaxEigVal);
		
		double r11 = 2.0*q0*q0-1.0+2.0*q1*q1;
		double r12 = 2.0*(q1*q2-q0*q3);
		double r13 = 2.0*(q1*q3+q0*q2);
		
		double r21 = 2.0*(q1*q2+q0*q3);
		double r22 = 2.0*q0*q0-1.0+2.0*q2*q2;
		double r23 = 2.0*(q2*q3-q0*q1);
		
		double r31 = 2.0*(q1*q3-q0*q2);
		double r32 = 2.0*(q2*q3+q0*q1);
		double r33 = 2.0*q0*q0-1.0+2.0*q3*q3;
		
		double tx = X0 - (r11*x0 + r12*y0 + r13*z0);
		double ty = Y0 - (r21*x0 + r22*y0 + r23*z0);
		double tz = Z0 - (r31*x0 + r32*y0 + r33*z0);
		
		DenseMatrix R = new DenseMatrix(new double[][] {
			{r11, r12, r13},
			{r21, r22, r23},
			{r31, r32, r33},
		});
		
		double eulerAngles[] = MathExtension.rotationMatrix3D2EulerAngles(R, EulerAngleConventionType.XYZ);
		double omega = eulerAngles[0];
		double phi   = eulerAngles[1];
		double kappa = eulerAngles[2];
		
		Orientation orientation = new Orientation(TYPE.RIGID_BODY);
		orientation.get(ParameterType.RIGID_BODY_COORDINATE_X).setValue(tx);
		orientation.get(ParameterType.RIGID_BODY_COORDINATE_Y).setValue(ty);
		orientation.get(ParameterType.RIGID_BODY_COORDINATE_Z).setValue(tz);
		
		orientation.get(ParameterType.RIGID_BODY_OMEGA).setValue(omega);
		orientation.get(ParameterType.RIGID_BODY_PHI).setValue(phi);
		orientation.get(ParameterType.RIGID_BODY_KAPPA).setValue(kappa);
		
		return orientation;
	}
}

