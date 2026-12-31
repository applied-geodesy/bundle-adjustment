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

package org.applied_geodesy.adjustment.bundle.orientation;

import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.Map;

import org.applied_geodesy.adjustment.bundle.parameter.ParameterType;
import org.applied_geodesy.adjustment.bundle.parameter.UnknownParameter;

public class Orientation implements Iterable<UnknownParameter<Orientation>> {
	public static enum TYPE {CAMERA, RIGID_BODY};
	private Map<ParameterType, UnknownParameter<Orientation>> params = new LinkedHashMap<ParameterType, UnknownParameter<Orientation>>(6);
	private final ParameterType X, Y, Z, OMEGA, PHI, KAPPA;
	public Orientation(TYPE type) {
		switch (type) {			
		case RIGID_BODY:
			this.X = ParameterType.RIGID_BODY_COORDINATE_X;
			this.Y = ParameterType.RIGID_BODY_COORDINATE_Y;
			this.Z = ParameterType.RIGID_BODY_COORDINATE_Z;
			
			this.OMEGA = ParameterType.RIGID_BODY_OMEGA;
			this.PHI   = ParameterType.RIGID_BODY_PHI;
			this.KAPPA = ParameterType.RIGID_BODY_KAPPA;
			break;
		case CAMERA:
		default:
			this.X = ParameterType.CAMERA_COORDINATE_X; 
			this.Y = ParameterType.CAMERA_COORDINATE_Y; 
			this.Z = ParameterType.CAMERA_COORDINATE_Z; 
			
			this.OMEGA = ParameterType.CAMERA_OMEGA; 
			this.PHI   = ParameterType.CAMERA_PHI; 
			this.KAPPA = ParameterType.CAMERA_KAPPA;
			break;
		}
		this.init();
	}
	
	private void init() {
		this.params.put(this.X, new UnknownParameter<Orientation>(this.X, this));
		this.params.put(this.Y, new UnknownParameter<Orientation>(this.Y, this));
		this.params.put(this.Z, new UnknownParameter<Orientation>(this.Z, this));

		this.params.put(this.OMEGA, new UnknownParameter<Orientation>(this.OMEGA, this));
		this.params.put(this.PHI,   new UnknownParameter<Orientation>(this.PHI, this));
		this.params.put(this.KAPPA, new UnknownParameter<Orientation>(this.KAPPA, this));
	}

	public UnknownParameter<Orientation> get(ParameterType parameterType) {
		return this.params.get(parameterType);
	}
	
	public double[][] getRotationMatrix() {
		
		double omega = this.params.get(this.OMEGA).getValue();
		double phi   = this.params.get(this.PHI).getValue();
		double kappa = this.params.get(this.KAPPA).getValue();
		
		double cosOmega = Math.cos(omega);
		double sinOmega = Math.sin(omega);
		
		double cosPhi = Math.cos(phi);
		double sinPhi = Math.sin(phi);
		
		double cosKappa = Math.cos(kappa);
		double sinKappa = Math.sin(kappa);

		// Rotation matrix (Eq 2.30, p. 61)
		double r11 =  cosPhi * cosKappa;
		double r12 = -cosPhi * sinKappa;
		double r13 =  sinPhi;

		double r21 =  cosOmega * sinKappa + sinOmega * sinPhi * cosKappa;
		double r22 =  cosOmega * cosKappa - sinOmega * sinPhi * sinKappa;
		double r23 = -sinOmega * cosPhi;

		double r31 = sinOmega * sinKappa - cosOmega * sinPhi * cosKappa;
		double r32 = sinOmega * cosKappa + cosOmega * sinPhi * sinKappa;
		double r33 = cosOmega * cosPhi;

		return new double[][] {
			{r11, r12, r13},
			{r21, r22, r23},
			{r31, r32, r33}
		};
	}
	
	@Override
	public Iterator<UnknownParameter<Orientation>> iterator() {
		return params.values().iterator();
	}

	@Override
	public String toString() {
		return "Orientation:" 
				+ System.lineSeparator()
				+ "X     = " + this.params.get(this.X).getValue()
				+ System.lineSeparator()
				+ "Y     = " + this.params.get(this.Y).getValue()
				+ System.lineSeparator()
				+ "Z     = " + this.params.get(this.Z).getValue()
				+ System.lineSeparator()
				+ "omega = " + this.params.get(this.OMEGA).getValue()
				+ System.lineSeparator()
				+ "phi   = " + this.params.get(this.PHI).getValue()
				+ System.lineSeparator()
				+ "kappa = " + this.params.get(this.KAPPA).getValue();
	}
}
