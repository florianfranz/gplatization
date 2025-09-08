import geopandas as gpd
import numpy as np
from shapely.geometry import MultiPolygon
TE_path = ""
gdf = gpd.read_file(TE_path)

def lonlat_to_cartesian(lon, lat):
    """Convert lon/lat in degrees to unit Cartesian coordinates on a sphere."""
    lon_rad = np.radians(lon)
    lat_rad = np.radians(lat)
    x = np.cos(lat_rad) * np.cos(lon_rad)
    y = np.cos(lat_rad) * np.sin(lon_rad)
    z = np.sin(lat_rad)
    return np.vstack((x, y, z)).T

def kabsch(P, Q):
    """
    Compute rotation matrix using Kabsch algorithm.
    P and Q are Nx3 arrays of unit vectors.
    """
    C = np.dot(P.T, Q)
    V, S, Wt = np.linalg.svd(C)
    d = np.sign(np.linalg.det(np.dot(V, Wt)))
    D = np.diag([1, 1, d])
    R = np.dot(V, np.dot(D, Wt))
    return R

def rotation_to_euler_pole(R):
    """
    Extract rotation axis and angle from a rotation matrix.
    """
    angle = np.degrees(np.arccos((np.trace(R) - 1) / 2))
    # eigenvector of R with eigenvalue ~1
    eigvals, eigvecs = np.linalg.eig(R)
    axis = np.real(eigvecs[:, np.isclose(eigvals, 1)])
    axis = axis[:, 0] / np.linalg.norm(axis[:, 0])
    # convert axis (x,y,z) to lon/lat
    lon = np.degrees(np.arctan2(axis[1], axis[0]))
    lat = np.degrees(np.arcsin(axis[2]))
    return lat, lon, angle


name_terr_dict = {}
current_id = 0

filter_000 = gdf[gdf["APPEARANCE"] == 0]
print(filter_000)
for name in filter_000["NAME_TERR"]:
    if name not in name_terr_dict:
        name_terr_dict[name] = current_id
        print(name,current_id)
        current_id += 1

# Prepare output lines
output_lines = ["ID\tRECON_AGE\tLAT\tLON\tANGLE\tREF!\tNAME"]

for name in name_terr_dict:
    name_filter = gdf[gdf["NAME_TERR"] == name]
    ref_polyg = name_filter[name_filter["APPEARANCE"] == 0]
    if not ref_polyg.empty:
        ref_geom = ref_polyg.geometry.iloc[0]
    else:
        print(f"No geometry found for {name} with APPEARANCE == 0")
        continue
    if isinstance(ref_geom, MultiPolygon):
        coords_000 = np.array(ref_geom.geoms[0].exterior.coords)
    elif ref_geom.geom_type == "Polygon":
        coords_000 = np.array(ref_geom.exterior.coords)
    else:
        raise TypeError(f"Unsupported geometry type: {geom.geom_type}")
    for age in name_filter["APPEARANCE"]:
        polyg = name_filter[name_filter["APPEARANCE"] == age]
        geom = polyg.geometry.iloc[0]
        if isinstance(geom, MultiPolygon):
            coords_age = np.array(geom.geoms[0].exterior.coords)
        elif geom.geom_type == "Polygon":
            coords_age = np.array(geom.exterior.coords)
        else:
            raise TypeError(f"Unsupported geometry type: {geom.geom_type}")
        P = lonlat_to_cartesian(coords_000[:, 0], coords_000[:, 1])
        Q = lonlat_to_cartesian(coords_age[:, 0], coords_age[:, 1])

        n = min(len(P), len(Q))
        P, Q = P[:n], Q[:n]

        R = kabsch(P, Q)
        lat, lon, angle = rotation_to_euler_pole(R)
        if lon + 180 >= 360:
            lon = lon + 180 - 360
        else:
            lon = lon + 180

        lat = -lat
        if np.isnan(angle):
            angle = 0
            lat = 90
            lon = 0
        print(f"AGE : {age}")
        print(f"TE :  {name}")
        print(f"Euler Pole Latitude: {lat:.4f}°")
        print(f"Euler Pole Longitude: {lon:.4f}°")
        print(f"Rotation Angle: {angle:.4f}°")

        line = f"{name_terr_dict[name]}\t{age}\t{lat:.4f}\t{lon:.4f}\t{angle:.4f}\t000!\t{name}"
        output_lines.append(line)

# Write to PAN_TE.rot
with open(r"C:\Users\franzisf\PycharmProjects\gplatization\PAN_TE.rot", "w") as f:
    for line in output_lines:
        f.write(line + "\n")

print("File 'PAN_TE.rot' has been created successfully.")



