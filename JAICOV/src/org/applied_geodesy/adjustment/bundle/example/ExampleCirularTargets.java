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

package org.applied_geodesy.adjustment.bundle.example;

import java.io.IOException;
import java.sql.SQLException;
import java.util.Locale;
import java.util.Map;

import org.applied_geodesy.adjustment.bundle.CircularTarget;
import org.applied_geodesy.adjustment.bundle.ObjectCoordinate;
import org.applied_geodesy.adjustment.bundle.camera.Camera;
import org.applied_geodesy.adjustment.bundle.camera.Image;
import org.applied_geodesy.adjustment.bundle.camera.ImageCoordinate;
import org.applied_geodesy.adjustment.bundle.util.Utilities;
import org.applied_geodesy.adjustment.bundle.util.Utilities.DISPERSION_TYPE;
import org.applied_geodesy.util.io.reader.ObjectCoordinateAndNormalFlatFileReader;
import org.applied_geodesy.util.io.reader.aicon.EORFileReader;
import org.applied_geodesy.util.io.reader.aicon.IORFileReader;
import org.applied_geodesy.util.io.reader.aicon.PHCFileReader;

import no.uib.cipr.matrix.DenseVector;
import no.uib.cipr.matrix.NotConvergedException;
import no.uib.cipr.matrix.Vector;

public class ExampleCirularTargets {

	public static void main(String[] args) throws IOException, SQLException, IllegalArgumentException, NotConvergedException {
		// Prevent warning of (missing) native implementation
		System.setProperty("com.github.fommil.netlib.BLAS",   "com.github.fommil.netlib.F2jBLAS");
		System.setProperty("com.github.fommil.netlib.LAPACK", "com.github.fommil.netlib.F2jLAPACK");
		System.setProperty("com.github.fommil.netlib.ARPACK", "com.github.fommil.netlib.F2jARPACK");

		final String basepath = "example/example";
		
		// Read coordinates of object points with matker normals
		ObjectCoordinateAndNormalFlatFileReader coordReader = new ObjectCoordinateAndNormalFlatFileReader(basepath + ".xyz", 5.0);
		Map<String, ObjectCoordinate> coordinates = coordReader.readAndImport();
		
		// Read interior orientation and create camera object
		IORFileReader iorReader = new IORFileReader(basepath + ".ior");
		Camera camera = iorReader.readAndImport();

		// Read taken images and exterior orientation parameters of images
		EORFileReader eorReader = new EORFileReader(basepath + ".eor", camera);
		eorReader.readAndImport();

		// Read image coordinates and add to camera
		PHCFileReader phcReader = new PHCFileReader(basepath + ".phc", camera, coordinates);
		phcReader.readAndImport();

		double sigma0 = 0.0005; // AICON Standard
		
		// Estimate confidence ellipse
		for (ObjectCoordinate coordinate : coordinates.values()) {
			System.out.println("Image coordinates of point " + coordinate.getName());
			Utilities.setImageCoordinateDispersion(coordinate, sigma0, DISPERSION_TYPE.HELMERT, Boolean.TRUE);
			for (Image image : coordinate) {
				ImageCoordinate imageCoordinate = image.get(coordinate);
				double varx = imageCoordinate.getX().getVariance();
				double vary = imageCoordinate.getY().getVariance();
				double rho  = imageCoordinate.getCorrelationCoefficientXY();
				double covar = rho * Math.sqrt(varx * vary);
				double det = varx * vary - covar * covar;
				double helm = Math.sqrt(varx + vary);
				
				System.out.println(String.format(Locale.ENGLISH, "%-10s = %+15.10f", "sigma X",   Math.sqrt(varx)));
				System.out.println(String.format(Locale.ENGLISH, "%-10s = %+15.10f", "sigma Y",   Math.sqrt(vary)));
				System.out.println(String.format(Locale.ENGLISH, "%-10s = %+15.10f", "rho(x,y)",  rho));
				System.out.println(String.format(Locale.ENGLISH, "%-10s = %+15.10f (%+.10f)", "Helmert", helm, Math.hypot(sigma0, sigma0)));
				System.out.println(String.format(Locale.ENGLISH, "%-10s = %+15.6e (%+.6e)",   "det(Disp)", det, Math.pow(sigma0, 4)));
			}
			System.out.println();
		}

		// Deriving marker normals from (confidence) ellipses
		// This is for illustrative purposes only, since the normal vectors are already known in this example.
		char axis[] = new char[]{'u', 'v', 'w'};
		for (ObjectCoordinate coordinate : coordinates.values()) {
			
			CircularTarget target = coordinate.getCircularTarget();
			Vector normal = new DenseVector(new double[] {target.getNormalX(), target.getNormalY(), target.getNormalZ() });
			Vector derivedNormal = Utilities.deriveCameraFrameBasedMarkerNormalFromProjectedEllipse(coordinate);
			
			if (derivedNormal != null) {
				System.out.println("Normal of point " + coordinate.getName());
				for (int row = 0; row < axis.length; row++) 
					System.out.println(String.format(Locale.ENGLISH, "%c: %+12.10f vs. %+12.10f", axis[row], normal.get(row), derivedNormal.get(row)));
			}
			else {
				System.err.println("Could not reconstruct marker normal for point " + coordinate.getName());
			}
			System.out.println();
		}
	}

}
