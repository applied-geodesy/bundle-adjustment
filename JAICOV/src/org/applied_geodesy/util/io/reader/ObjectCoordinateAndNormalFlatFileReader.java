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

package org.applied_geodesy.util.io.reader;

import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.sql.SQLException;
import java.util.LinkedHashMap;
import java.util.Map;

import org.applied_geodesy.adjustment.bundle.ObjectCoordinate;

public class ObjectCoordinateAndNormalFlatFileReader extends SourceFileReader<Map<String, ObjectCoordinate>> {
	private Map<String, ObjectCoordinate> coordinates = new LinkedHashMap<String, ObjectCoordinate>();
	private double markerRadius = 0;
	
	public ObjectCoordinateAndNormalFlatFileReader() {
		this.reset();
	}
	
	public ObjectCoordinateAndNormalFlatFileReader(String fileName, double markerRadius) {
		this(new File(fileName).toPath(), markerRadius);
	}

	public ObjectCoordinateAndNormalFlatFileReader(File sf, double markerRadius) {
		this(sf.toPath(), markerRadius);
	}
	
	public ObjectCoordinateAndNormalFlatFileReader(Path path, double markerRadius) {
		super(path);
		this.reset();
		this.markerRadius = markerRadius;
	}
	
	@Override
	public void reset() {
		if (this.coordinates == null) 
			this.coordinates = new LinkedHashMap<String, ObjectCoordinate>();
		
		this.coordinates.clear();
	}

	@Override
	public Map<String, ObjectCoordinate> readAndImport() throws IOException, SQLException {
		this.reset();
		this.ignoreLinesWhichStartWith("#");
		
		super.read();
		return this.coordinates;
	}

	@Override
	public void parse(String line) {
		line = line.trim();
		
		ObjectCoordinate coordinate = null;
		try {
			
			String columns[] = line.split("\\s+");
			if (columns.length < 7)
				return;
			
			String name = columns[0].trim(); 
			double x = Double.parseDouble(columns[1].trim());
			double y = Double.parseDouble(columns[2].trim());
			double z = Double.parseDouble(columns[3].trim());
			
			double u = Double.parseDouble(columns[4].trim());
			double v = Double.parseDouble(columns[5].trim());
			double w = Double.parseDouble(columns[6].trim());
			
			double r = (columns.length >= 8) ? Double.parseDouble(columns[7].trim()) : this.markerRadius;
			
			boolean datum = name.length() < 4;
			
			coordinate = new ObjectCoordinate(name, x, y, z, u, v, w, r);
			coordinate.setDatum(datum);
			this.coordinates.put(name, coordinate);
		}
		catch (Exception err) {
			err.printStackTrace();
			return;
		}	
	}
}