"""FITS table schemas for mass-transfer masks."""

from astropy.io import fits
from astropy.table import Table


SYSTEM_MASK_COLUMNS = (
    'MASKSPBH1', 'MASKSPBH2', 'MASKSPunb', 'MASKSPdco', 'MASKSPmrgr', 'MASKMTinSP', 'ORBITALPERIODSP',
)
TRANSFER_MASK_COLUMNS = (
    'MASKPREMTBH1', 'MASKPREMTBH2', 'MASKPREMTBHNS1', 'MASKPREMTBHNS2', 'MASKPREMTBHMS1', 'MASKPREMTBHMS2',
    'MASKPREMTnonBH', 'MASKPREMTSEMAJ', 'MASKPREMTnegCE', 'MASKPREMTposCE', 'MASKFIRSTMT',
    'MASKPSTMTBH1', 'MASKPSTMTBH2', 'MASKPSTMTBHNS1', 'MASKPSTMTBHNS2', 'MASKPSTMTBHMS1', 'MASKPSTMTBHMS2',
    'MASKPSTMTnonBH', 'MASKPSTMTSEMAJ', 'MASKPSTMTnegCE', 'MASKPSTMTposCE', 'MASKLASTMT',
    'MASKTYPECHANGE1', 'MASKTYPECHANGE2', 'ORBITALPERIODPREMT', 'ORBITALPERIODPSTMT', 'MASKPREMTORBPER',
    'COSIPREMT', 'MASKPSTMTORBPER', 'COSIPSTMT', 'MASKPREMTSEARCHABILITY', 'MASKPSTMTSEARCHABILITY',
    'CEAFTERMT', 'MASKPREMTSEMAJ_masuda', 'MASKPSTMTSEMAJ_masuda', 'MASKPREMTORBPER_masuda',
    'MASKPSTMTORBPER_masuda',
)


def build_mask_hdus(system_columns, transfer_columns):
    """Build the system and transfer mask HDUs in their established order."""
    return (fits.BinTableHDU(Table(data=system_columns, names=SYSTEM_MASK_COLUMNS)),
            fits.BinTableHDU(Table(data=transfer_columns, names=TRANSFER_MASK_COLUMNS)))