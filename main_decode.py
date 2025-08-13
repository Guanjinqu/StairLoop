
from numpy import array
import commpy.channelcoding.convcode as cc


from load_conf import load_config,get_label
import sys
import copy
import random
random.seed(1)

config_dict = load_config()


H_matrix = config_dict["H_matrix"]
G_matrix = config_dict["G_matrix"]
trellis = config_dict["trellis"]
pr_dict = config_dict["pr_dict"]
name= config_dict["name"]
if config_dict["high_err_mode"] == True:
    from decode_mpi_h import Decode_mpi_unit
elif config_dict["wifi_ldpc_mode"] == True:
    from decode_mpi_wifi import Decode_mpi_unit
    from utilities import get_systematic_LDPC
    from bitstring import BitArray, Bits
    from ldpc.decoder import DecoderWiFi, bsc_llr
    from ldpc.encoder import EncoderWiFi
    from ldpc.wifi_spec_codes import WiFiSpecCode
    from ldpc.utils import QCFile
    enc = EncoderWiFi(WiFiSpecCode.N1296_R12)
    h = enc.h
    H_matrix, G_matrix = get_systematic_LDPC(h)
else:
    from decode_mpi import Decode_mpi_unit



unit3 = Decode_mpi_unit (
    
    G_matrix ,
    H_matrix,
    trellis,
    msg_name = name,
    pr_dict = pr_dict,
    msg_length = config_dict["msg_length"],
    index_length = config_dict["index_length"] ,
    block_num = config_dict["block_num"],
    iterations = config_dict["iterations"],
    mpi_mode = True,
    output_mode = config_dict["output_mode"],
    acc_mode = config_dict["acc_mode"],
    input_name= config_dict["input_file_name"],
    raw_length = config_dict["raw_length"],
    output_name = config_dict["output_file_name"]
    

)
unit3.fast_decode()


