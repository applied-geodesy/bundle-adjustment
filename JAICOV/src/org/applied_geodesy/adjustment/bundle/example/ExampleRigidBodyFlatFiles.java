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

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;

import org.applied_geodesy.adjustment.EstimationStateType;
import org.applied_geodesy.adjustment.EstimationType;
import org.applied_geodesy.adjustment.bundle.BundleAdjustment;
import org.applied_geodesy.adjustment.bundle.ObjectCoordinate;
import org.applied_geodesy.adjustment.bundle.ScaleBar;
import org.applied_geodesy.adjustment.bundle.BundleAdjustment.MatrixInversion;
import org.applied_geodesy.adjustment.bundle.camera.Camera;
import org.applied_geodesy.adjustment.bundle.camera.Image;
import org.applied_geodesy.adjustment.bundle.camera.ImageCoordinate;
import org.applied_geodesy.adjustment.bundle.camera.distortion.AffinityShearDistortionModel;
import org.applied_geodesy.adjustment.bundle.camera.distortion.DistortionModel;
import org.applied_geodesy.adjustment.bundle.camera.distortion.RadiallySymmetricDistortionModel;
import org.applied_geodesy.adjustment.bundle.camera.orientation.InteriorOrientation;
import org.applied_geodesy.adjustment.bundle.orientation.Orientation;
import org.applied_geodesy.adjustment.bundle.parameter.ObservationParameter;
import org.applied_geodesy.adjustment.bundle.parameter.PolynomialCoefficient;
import org.applied_geodesy.adjustment.bundle.parameter.RigidBodyGroup;
import org.applied_geodesy.adjustment.bundle.parameter.RigidBodyOrientation;
import org.applied_geodesy.adjustment.bundle.parameter.UnknownParameter;
import org.applied_geodesy.util.io.reader.aicon.EORFileReader;
import org.applied_geodesy.util.io.reader.aicon.IORFileReader;
import org.applied_geodesy.util.io.reader.aicon.OBCFileReader;
import org.applied_geodesy.util.io.reader.aicon.PHCFileReader;
import org.applied_geodesy.util.io.reader.aicon.ScaleFileReader;

import no.uib.cipr.matrix.DenseMatrix;
import no.uib.cipr.matrix.Matrix;
import no.uib.cipr.matrix.MatrixEntry;
import no.uib.cipr.matrix.UpperSPDPackMatrix;

public class ExampleRigidBodyFlatFiles {
	
	public static void main(String[] args) throws Exception {
		// Prevent warning of (missing) native implementation
		System.setProperty("com.github.fommil.netlib.BLAS",   "com.github.fommil.netlib.F2jBLAS");
		System.setProperty("com.github.fommil.netlib.LAPACK", "com.github.fommil.netlib.F2jLAPACK");
		System.setProperty("com.github.fommil.netlib.ARPACK", "com.github.fommil.netlib.F2jARPACK");

		long t = System.currentTimeMillis();
		
		final String basepath = "example/example";
		
		// Read coordinates of object points
		OBCFileReader obcReader = new OBCFileReader(basepath + ".obc");
		Map<String, ObjectCoordinate> coordinates = obcReader.readAndImport();
		
		// Read scalebar definition
		ScaleFileReader scaleReader = new ScaleFileReader(basepath + ".scale", coordinates);
		Collection<ScaleBar> scaleBars = scaleReader.readAndImport();
		
		// Read interior orientation and create camera object
		IORFileReader iorReader = new IORFileReader(basepath + ".ior");
		Camera camera = iorReader.readAndImport();
		
		// Fixing some interior orientation parameters
		DistortionModel distortionModel = camera.getDistortionModel(DistortionModel.Type.RADIAL_DISTORTION);
		((RadiallySymmetricDistortionModel)distortionModel).get(3).setColumn(Integer.MAX_VALUE);
		
		distortionModel = camera.getDistortionModel(DistortionModel.Type.AFFINITY_AND_SHEAR);
		((AffinityShearDistortionModel)distortionModel).getCx().setColumn(Integer.MAX_VALUE);
		((AffinityShearDistortionModel)distortionModel).getCy().setColumn(Integer.MAX_VALUE);
		
		// Read taken images and exterior orientation parameters of images
		EORFileReader eorReader = new EORFileReader(basepath + ".eor", camera);
		eorReader.readAndImport();

		// Read image coordinates and add to camera
		PHCFileReader phcReader = new PHCFileReader(basepath + ".phc", camera, coordinates);
		phcReader.readAndImport();
		
		// Adapt stochastic model
		// !!! This step is not mandatory, just for demonstrations !!!
		double sigma0 = 3.5;
		for (Image image : camera) {
			// Call the images taken from this camera object
			// and extract the image coordinates
			for (ImageCoordinate imageCoordinate : image) {
				imageCoordinate.getX().setVariance(sigma0*sigma0*imageCoordinate.getX().getVariance());
				imageCoordinate.getY().setVariance(sigma0*sigma0*imageCoordinate.getY().getVariance());
			}
		}
		
		// Define rigid body (point names start with 1xx)
		// !!! This step is not mandatory, just for demonstrations !!!
		List<ObservationParameter<? extends UnknownParameter<ObjectCoordinate>>> rigidBodyCoordinates = new ArrayList<ObservationParameter<? extends UnknownParameter<ObjectCoordinate>>>();

		// Random stochastic model (reproducible)
		Random random = new Random(0);
		double sigmaXYZ = 0.5;

		for (ObjectCoordinate objectCoordinate : coordinates.values()) {
			if (objectCoordinate.getName().length() > 3)
				objectCoordinate.setDatum(Boolean.FALSE);

			if (objectCoordinate.getName().length() == 3 && objectCoordinate.getName().startsWith("1")) {
				objectCoordinate.setDatum(Boolean.FALSE);

				ObservationParameter<UnknownParameter<ObjectCoordinate>> obsX = new ObservationParameter<UnknownParameter<ObjectCoordinate>>(objectCoordinate.getX());
				ObservationParameter<UnknownParameter<ObjectCoordinate>> obsY = new ObservationParameter<UnknownParameter<ObjectCoordinate>>(objectCoordinate.getY());
				ObservationParameter<UnknownParameter<ObjectCoordinate>> obsZ = new ObservationParameter<UnknownParameter<ObjectCoordinate>>(objectCoordinate.getZ());

				// Add some noise to observations
				obsX.addValue(random.nextGaussian(0, sigmaXYZ));
				obsY.addValue(random.nextGaussian(0, sigmaXYZ));
				obsZ.addValue(random.nextGaussian(0, sigmaXYZ));

				// If only variances (or standard deviations) are known, simply add the corresponding values directly to the observations to save memory
				// obsX.setVariance(Math.pow(random.nextGaussian(0, sigmaXYZ), 2));
				// obsY.setVariance(Math.pow(random.nextGaussian(0, sigmaXYZ), 2));
				// obsZ.setVariance(Math.pow(random.nextGaussian(0, sigmaXYZ), 2));

				rigidBodyCoordinates.add(obsX);
				rigidBodyCoordinates.add(obsY);
				rigidBodyCoordinates.add(obsZ);
			}
		}

		// Create a fully populated dispersion matrix D = U'*U
		int size = rigidBodyCoordinates.size();
		DenseMatrix U = new DenseMatrix(size, size);
		for (MatrixEntry element : U) 
			element.set(random.nextGaussian(0, sigmaXYZ));

		DenseMatrix V = new DenseMatrix(U, Boolean.TRUE);
		UpperSPDPackMatrix dispersion = new UpperSPDPackMatrix(size);
		U.transAmult(V, dispersion);
		RigidBodyGroup rigidBodyGroup = new RigidBodyGroup(dispersion, rigidBodyCoordinates);	
		
		
		// Create an adjustment object
		BundleAdjustment adjustment = new BundleAdjustment();
		// Add camera(s) and images to adjustment object
		adjustment.add(camera);
		// Add scale bar(s) to adjustment object
		for (ScaleBar scaleBar : scaleBars)
			adjustment.add(scaleBar);
		// Add rigid body group to adjustment object
		adjustment.add(rigidBodyGroup);
		
		
		// Add a listener to get notifications of the adjustment process (not required)
		adjustment.addPropertyChangeListener(new AdjustmentPropertyChangeListener());
		// Select the estimation type, e.g., L2Norm or Simulation
		adjustment.setEstimationType(EstimationType.L2NORM);
		// Use NONE, if the dispersion matrix is not required
		adjustment.setInvertNormalEquation(MatrixInversion.REDUCED);
		// Call estimate to start the bundle adjustment
		EstimationStateType estimationStateType = adjustment.estimateModel();
		// Check the result
		if (estimationStateType != EstimationStateType.ERROR_FREE_ESTIMATION) {
			System.err.println("Error, bundle adjustment fails...");
		}
		else {
			System.out.println("Bundle adjustment finished successfully...");

			// derive dispersion of parameters
			Matrix D = adjustment.getCofactorMatrix();
			if (D != null)
				D.scale(adjustment.getVarianceFactorAposteriori());
			
			String template = "%10s\t%+16.5f\t%+16.5f\t%+16.5f\t%+12.5f\t%+12.5f\t%+12.5f\t%1s";

			// print coordinates of object points and related uncertainties
			Collection<ObjectCoordinate> objectCoordinates = adjustment.getObjectCoordinates();
			for (ObjectCoordinate objectCoordinate : objectCoordinates) {
				UnknownParameter<ObjectCoordinate> X = objectCoordinate.getX();
				UnknownParameter<ObjectCoordinate> Y = objectCoordinate.getY();
				UnknownParameter<ObjectCoordinate> Z = objectCoordinate.getZ();

				// indicate datum point (d) and new object points (n)
				char datum = objectCoordinate.isDatum() ? 'd' : 'n';

				double x = X.getValue();
				double y = Y.getValue();
				double z = Z.getValue();

				double ux = 0, uy = 0, uz = 0;

				if (D != null && X.getColumn() >= 0 && Y.getColumn() >= 0 && Z.getColumn() >= 0 && X.getColumn() != Integer.MAX_VALUE && Y.getColumn() != Integer.MAX_VALUE && Z.getColumn() != Integer.MAX_VALUE) {
					ux = Math.sqrt(Math.abs(D.get(X.getColumn(), X.getColumn())));
					uy = Math.sqrt(Math.abs(D.get(Y.getColumn(), Y.getColumn())));
					uz = Math.sqrt(Math.abs(D.get(Z.getColumn(), Z.getColumn())));
				}
				System.out.println(String.format(Locale.ENGLISH, template, objectCoordinate.getName(), x, y, z, ux, uy, uz, datum));
			}
			System.out.println();
			
			InteriorOrientation interiorOrientation = camera.getInteriorOrientation();
			for (UnknownParameter<?> unknownParameter : interiorOrientation) {
				System.out.println(String.format(Locale.ENGLISH, "%-27s = %+15.10f %s", unknownParameter.getParameterType().name(), unknownParameter.getValue(), unknownParameter.getColumn() == Integer.MAX_VALUE  ? "fixed" : ""));
			}
			
			System.out.println();
			
			Collection<DistortionModel> distortionModels = camera.getDistortionModels();
			for (DistortionModel model : distortionModels) {
				for (UnknownParameter<?> unknownParameter : model) {
					int order = (unknownParameter instanceof PolynomialCoefficient) ? ((PolynomialCoefficient<?>)unknownParameter).getOrder() : -1;
					System.out.println(String.format(Locale.ENGLISH, "%-27s = %+15.10f %s", unknownParameter.getParameterType().name() + (order < 0 ? "" : "(" + order + ")"), unknownParameter.getValue(), unknownParameter.getColumn() == Integer.MAX_VALUE  ? "fixed" : ""));
				}
			}

			System.out.println();
			
			RigidBodyOrientation rigidBodyOrientation = rigidBodyGroup.getRigidBodyOrientation();
			for (UnknownParameter<Orientation> orientationParameter : rigidBodyOrientation) {
				System.out.println(String.format(Locale.ENGLISH, "%-27s = %+15.10f %s", orientationParameter.getParameterType().name(), orientationParameter.getValue(), orientationParameter.getColumn() == Integer.MAX_VALUE  ? "fixed" : ""));
			}
			
			System.out.println();
			
			// print some statistical parameters
			System.out.println("Number of observations:           " + adjustment.getNumberOfObservations());
			System.out.println("Number of unknown parameters:     " + adjustment.getNumberOfUnknownParameters());
			System.out.println("Degree of freedom:                " + adjustment.getDegreeOfFreedom());
			System.out.println("Variances of unit weight:         1.0 : " + adjustment.getVarianceFactorAposteriori() / adjustment.getVarianceFactorApriori());
			System.out.println("Variances of unit weight (ratio): " + adjustment.getVarianceFactorApriori() + " : " + adjustment.getVarianceFactorAposteriori());
			System.out.println("Estimation time:                  " + ((System.currentTimeMillis() - t)/1000.0) + " sec");
			
			
			
		}
	}
}