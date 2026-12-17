"""Query-input units, separators, negative-zero declination and validation."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.coordinate_input import parse_coordinates


class CoordinateInputTests(unittest.TestCase):
    def test_single_values_are_always_degrees(self):
        self.assertEqual(parse_coordinates("180.25","-30.5"),(180.25,-30.5))
        self.assertEqual(parse_coordinates("12","+12"),(12.,12.))
        self.assertEqual(parse_coordinates("1.8e2","3e1"),(180.,30.))
    def test_colon_and_space_hms_dms(self):
        for ra,dec in [("12:19:35.934","-12:19:35.934"),("12 19 35.934","-12 19 35.934"),
                       ("  12 : 19 : 35.934  "," -12   19   35.934 ")]:
            with self.subTest(ra=ra,dec=dec):
                result=parse_coordinates(ra,dec)
                self.assertAlmostEqual(result[0],184.899725,places=11)
                self.assertAlmostEqual(result[1],-12.326648333333334,places=11)
    def test_each_axis_can_use_its_own_format(self):
        self.assertEqual(parse_coordinates("180.25","-12:30:00"),(180.25,-12.5))
        ra,dec=parse_coordinates("12:30:00","-30.25")
        self.assertAlmostEqual(ra,187.5)
        self.assertEqual(dec,-30.25)
    def test_negative_zero_poles_and_omitted_seconds(self):
        self.assertEqual(parse_coordinates("0:00:00","-00:30:00"),(0.,-.5))
        self.assertEqual(parse_coordinates("00 00 00","+90 00 00"),(0.,90.))
        self.assertEqual(parse_coordinates("0","-90:00:00"),(0.,-90.))
        ra,dec=parse_coordinates("12:19.5","-00 30")
        self.assertAlmostEqual(ra,184.875)
        self.assertEqual(dec,-.5)
    def test_unicode_minus_and_fullwidth_separators(self):
        ra,dec=parse_coordinates("１２：１９：３５．９３４","−00:30:00")
        self.assertAlmostEqual(ra,184.899725)
        self.assertEqual(dec,-.5)
    def test_out_of_range_fields_and_malformed_inputs_are_rejected(self):
        invalid=[("24:00:00","0"),("360","0"),("-1","0"),("-00:01:00","0"),
                 ("12:60:00","0"),("12:19:60","0"),("12:-1:20","0"),("12:19.5:30","0"),
                 ("12::35","0"),("12:19 35","0"),("12 19 35 40","0"),("12.5:30:00","0"),
                 ("nan","0"),("inf","0"),("1e999","0"),("","0"),
                 ("0","+90:00:01"),("0","-90:00:01"),("0","91"),("0","-00:-30:00"),("0","nan")]
        for ra,dec in invalid:
            with self.subTest(ra=ra,dec=dec),self.assertRaises(ValueError):
                parse_coordinates(ra,dec)


if __name__=="__main__":unittest.main()
