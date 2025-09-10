import geopandas as gpd
import numpy as np
from shapely.geometry import MultiPolygon, Point
import math
import matplotlib.pyplot as plt
TE_path = r""
gdf = gpd.read_file(TE_path)
DegToRad = (math.pi / 180)
RadToDeg = (180 / math.pi)
mToDeg = 8.99321*(10**-6)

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

def check_rotation(init_000, coords_age, lon,lat,angle,tolerance=0.1):
    p_axe = Point(lon,lat)
    p_omega = angle
    p_point_in = Point(init_000[0],init_000[1])
    p_point_out = manodina(p_point_in,p_axe,p_omega)

    """plt.figure(figsize=(6, 6))
    plt.plot(coords_age[:, 0], coords_age[:, 1], 'b-', label='coords_age polygon')
    plt.plot(p_point_out.x, p_point_out.y, 'ro', label='p_point_out')

    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.title('Simple Plot of coords_age and p_point_out')
    plt.legend()
    plt.grid(True)
    plt.show()"""
    match_found = False
    for point in coords_age:
        p_age = Point(point[0],point[1])
        if p_point_out.distance(p_age) <= tolerance:
            match_found = True
            break
    if not match_found:
        match_2_found = False
        print(f"point out is not within tolerance of any point in coords_age: {p_point_out}")
        angle = -angle
        p_omega_2 = angle
        p_point_out_2 = manodina(p_point_in, p_axe, p_omega_2)
        for point in coords_age:
            p_age = Point(point[0], point[1])
            if p_point_out_2.distance(p_age) <= tolerance:
                match_2_found = True
                print("Issue solved by reversing the angle")
                """plt.figure(figsize=(6, 6))
                plt.plot(coords_age[:, 0], coords_age[:, 1], 'b-', label='coords_age polygon')
                plt.plot(p_point_out_2.x, p_point_out_2.y, 'ro', label='p_point_out')

                plt.xlabel('Longitude')
                plt.ylabel('Latitude')
                plt.title('Simple Plot of coords_age and p_point_out_2')
                plt.legend()
                plt.grid(True)
                plt.show()"""
                break
        if not match_2_found:
            print("Still no match found after resolving the angle issue")
    return angle


def xyz2DI(p_X,p_Y,p_Z):
    R = math.sqrt(p_X**2 + p_Y**2 + p_Z **2)
    if math.sqrt(p_X**2+ p_Y**2) == 0:
        Dec = 0
    else:
        Dec = RadToDeg * math.acos(p_X / math.sqrt(p_X**2 + p_Y**2))
    if p_Y < 0:
        Dec = -Dec
    if R == 0:
        Inc = 0
    else:
        Inc = RadToDeg * math.asin(p_Z / R)
    point_out = Point(Dec,Inc)

    return point_out

#---------conversion from polar to cartesian coordinates  - DI2xyz- -----------
def DI2xyz(p_Point):
    R = 1
    Dec = p_Point.x
    Inc = p_Point.y
    X = R * math.cos(Dec * DegToRad) * math.cos(Inc * DegToRad)
    Y = R * math.sin(Dec * DegToRad) * math.cos(Inc * DegToRad)
    Z = R * math.sin(Inc * DegToRad)
    return X,Y,Z
def manodina(p_PointIn, p_Axe, p_Omega):
    Tetha = p_Omega * DegToRad
    px,py,pz = DI2xyz(p_PointIn)
    rx,ry,rz = DI2xyz(p_Axe)
    X = ((math.cos(Tetha) + (1 - math.cos(Tetha)) * rx**2) * px) + \
        (((1 - math.cos(Tetha)) * rx * ry - rz * math.sin(Tetha)) * py) + \
        (((1 - math.cos(Tetha)) * rx * rz + ry * math.sin(Tetha)) * pz)
    Y = (((1 - math.cos(Tetha)) * rx * ry + rz * math.sin(Tetha)) * px) +\
        ((math.cos(Tetha) + (1 - math.cos(Tetha)) * ry**2) * py) +\
        (((1 - math.cos(Tetha)) * ry * rz - rx * math.sin(Tetha)) * pz)
    Z = (((1 - math.cos(Tetha)) * rx * rz - ry * math.sin(Tetha)) * px) + \
        (((1 - math.cos(Tetha)) * ry * rz + rx * math.sin(Tetha)) * py) + \
        ((math.cos(Tetha) + (1 - math.cos(Tetha)) * rz**2) * pz)
    PointOut = xyz2DI(X, Y, Z)
    return PointOut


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
    init_coords_000 = coords_000[0]
    for age in name_filter["APPEARANCE"]:
        if age == 0:
            pass
        else:
            polyg = name_filter[name_filter["APPEARANCE"] == age]
            geom = polyg.geometry.iloc[0]
            if isinstance(geom, MultiPolygon):
                coords_age = np.array(geom.geoms[0].exterior.coords)
            elif geom.geom_type == "Polygon":
                coords_age = np.array(geom.exterior.coords)
            else:
                raise TypeError(f"Unsupported geometry type: {geom.geom_type}")
            init_coords_age = coords_age[0]
            P = lonlat_to_cartesian(coords_000[:, 0], coords_000[:, 1])
            Q = lonlat_to_cartesian(coords_age[:, 0], coords_age[:, 1])

            n = min(len(P), len(Q))
            P, Q = P[:n], Q[:n]

            R = kabsch(P, Q)
            lat, lon, angle = rotation_to_euler_pole(R)
            #check rotation
            angle = check_rotation(init_coords_000,coords_age,lon,lat,angle)
            """if lon + 180 >= 360:
                lon = lon + 180 - 360
            else:
                lon = lon + 180
            lat = -lat
            angle = -angle"""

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



