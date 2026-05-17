#!/usr/bin/env python

from pyastim import Impact

class Model(object):
    """
    ASTIM asteroid impact (later named Yucatan, Mexico)
    """

    def __init__(self, cfg_xml):
        self.imp = Impact()
        self.time_slice = 0 
        self.config_xml = cfg_xml

    def print_config(self, config_xml):
        print("\n\n\n   Linear Sound Propagation to visualize the Asteroid Impact 66.043 Million years ago in todays Yucatan, Mexico") 
        print("\n\n\n   impact configuration file name = ", self.config_xml)
        print("   output path is           ", self.imp.output_path.decode('utf-8'))
        print("   bathymetry path is at    ", self.imp.bathymetry_path.decode('utf-8'))

    def run_ASTIM(self, t_s):
        self.time_slice = t_s
        print("\n   run_Model for the Asteroid Impact code prepared for time-slice    Ma = ", self.time_slice)
        self.imp.run()
        print("\n    successfully terminated Asteroid Impact code for time-slice    Ma = ", self.time_slice)
        print("\n")


imp = Model("config_astim.xml")
imp.print_config("config_astim.xml")
imp.run_ASTIM(66)
