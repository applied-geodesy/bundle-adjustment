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

class Ellipse {
	private final double major, minor, phi, eccx, eccy;
	
	Ellipse(double major, double minor, double phi, double eccx, double eccy) {
		this.major = Math.abs(major);
		this.minor = Math.abs(minor);
		
		this.phi = phi;
		
		this.eccx = eccx;
		this.eccy = eccy;
	}
	
	public double getMajor() {
		return this.major;
	}

	public double getMinor() {
		return this.minor;
	}

	public double getAngle() {
		return this.phi;
	}
	
	public double getEccentricityX() {
		return this.eccx;
	}

	public double getEccentricityY() {
		return this.eccy;
	}
	
	@Override
	public String toString() {
		return "Ellipse:" 
				+ System.lineSeparator()
				+ "major = " + this.major 
				+ System.lineSeparator()
				+ "minor = " + this.minor
				+ System.lineSeparator()
				+ "phi   = " + this.phi
				+ System.lineSeparator()
				+ "eccX  = " + this.eccx
				+ System.lineSeparator()
				+ "eccY  = " + this.eccy;
	}
}
