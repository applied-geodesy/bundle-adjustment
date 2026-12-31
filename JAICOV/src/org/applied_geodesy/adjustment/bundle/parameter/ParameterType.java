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

package org.applied_geodesy.adjustment.bundle.parameter;

public enum ParameterType {
	
	/** Pricipal point x **/
	PRINCIPAL_POINT_X(111),
	/** Pricipal point y **/
	PRINCIPAL_POINT_Y(112),
	/** Pricipal distance c **/
	PRINCIPAL_DISTANCE(113),
	
	/** Polynomial coefficient of the radially symmetric distortion Ai **/
	RADIAL_POLYNOMIAL_A(121),
	
	/** Radial-asymmetric and tangential distortion Bi **/
	TANGENTIAL_POLYNOMIAL_B(131),
	/** Radial-asymmetric and tangential distortion Bx **/
	TANGENTIAL_DISTORTION_Bx(132),
	/** Radial-asymmetric and tangential distortion By **/
	TANGENTIAL_DISTORTION_By(133),
	
	/** Affinity and shear Cx **/
	AFFINITY_AND_SHEAR_Cx(141),
	/** Affinity and shear Cy **/
	AFFINITY_AND_SHEAR_Cy(142),
	
	/** Polynomial coefficient of the distance-dependent distortion Di **/
	DISTANCE_POLYNOMIAL_D(151),
	
	/** Polynomial coefficient for Zernike-based distortion in X **/
	ZERNIKE_POLYNOMIAL_X(161),
	/** Polynomial coefficient for Zernike-based distortion in Y **/
	ZERNIKE_POLYNOMIAL_Y(162),
	/** Polynomial coefficient for Zernike-based distortion Zi (defined as potential function) **/
	ZERNIKE_POLYNOMIAL_Z(163),
	
	/** Coordinate of camera position X0 **/
	CAMERA_COORDINATE_X(251),
	/** Coordinate of camera position Y0 **/
	CAMERA_COORDINATE_Y(252),
	/** Coordinate of camera position Z0 **/
	CAMERA_COORDINATE_Z(253),
	
	/** Orientation of camera Omega **/
	CAMERA_OMEGA(261),
	/** Orientation of camera Phi **/
	CAMERA_PHI(262),
	/** Orientation of camera Kappa **/
	CAMERA_KAPPA(263),
	
	/** Coordinate of object point X **/
	OBJECT_COORDINATE_X(311),
	/** Coordinate of object point Y **/
	OBJECT_COORDINATE_Y(312),
	/** Coordinate of object point Z **/
	OBJECT_COORDINATE_Z(313),
	
	/** Coordinate of planar image point xP **/
	IMAGE_COORDINATE_X(411),
	/** Coordinate of planar image point yP **/
	IMAGE_COORDINATE_Y(412),
	
	/** Scale bar s **/
	SCALE_BAR_LENGTH(511),
	
	/** Coordinate of rigid body shift dX **/
	RIGID_BODY_COORDINATE_X(711),
	/** Coordinate of rigid body shift dY **/
	RIGID_BODY_COORDINATE_Y(712),
	/** Coordinate of rigid body shift dZ **/
	RIGID_BODY_COORDINATE_Z(713),
	
	/** Orientation of rigid body Omega **/
	RIGID_BODY_OMEGA(721),
	/** Orientation of rigid body Phi **/
	RIGID_BODY_PHI(722),
	/** Orientation of rigid body Kappa **/
	RIGID_BODY_KAPPA(723),
	
	/** DLT Parameter **/
	DIRECT_LINEAR_TRANSFORMATION_B11(611),
	DIRECT_LINEAR_TRANSFORMATION_B12(612),
	DIRECT_LINEAR_TRANSFORMATION_B13(613),
	DIRECT_LINEAR_TRANSFORMATION_B14(614),
	
	DIRECT_LINEAR_TRANSFORMATION_B21(621),
	DIRECT_LINEAR_TRANSFORMATION_B22(622),
	DIRECT_LINEAR_TRANSFORMATION_B23(623),
	DIRECT_LINEAR_TRANSFORMATION_B24(624),
	
	DIRECT_LINEAR_TRANSFORMATION_B31(631),
	DIRECT_LINEAR_TRANSFORMATION_B32(632),
	DIRECT_LINEAR_TRANSFORMATION_B33(633)
	;
	
	private int id;
	private ParameterType(int id) {
		this.id = id;
	}

	public final int getId() {
		return id;
	}

	public static ParameterType getEnumByValue(int value) {
		for(ParameterType element : ParameterType.values()) {
			if(element.id == value)
				return element;
		}
		return null;
	}  
}	
