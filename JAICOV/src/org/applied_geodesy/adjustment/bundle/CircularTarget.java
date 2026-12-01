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


package org.applied_geodesy.adjustment.bundle;

public class CircularTarget {
	private final double radius;
	private double nx = 0, ny = 0, nz = 1;
	
	CircularTarget(double radius) {
		this.radius = Math.abs(radius);
	}
	
	public double getNormalX() {
		return this.nx;
	}
	
	public double getNormalY() {
		return this.ny;
	}
	
	public double getNormalZ() {
		return this.nz;
	}
	
	public double getRadius() {
		return this.radius;
	}
	
	public void setNormal(double nx, double ny, double nz) {
		double length = Math.sqrt(nx*nx + ny*ny + nz*nz);
		if (length == 0)
			throw new IllegalArgumentException("Error, vector length must be greater than zero, |n| = " + length);
		
		this.nx = nx / length;
		this.ny = ny / length;
		this.nz = nz / length;
	}
	
	@Override
	public String toString() {
		return "CircularTarget:" 
				+ System.lineSeparator()
				+ "r = " + this.radius
				+ System.lineSeparator()
				+ "u = " + this.nx
				+ System.lineSeparator()
				+ "v = " + this.ny
				+ System.lineSeparator()
				+ "w = " + this.nz;
	}
}
