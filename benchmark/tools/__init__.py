from benchmark.tools.msgf import MSGFReader
from benchmark.tools.sage import SageReader
from benchmark.tools.diann import DIANNReader
from benchmark.tools.alphadia import AlphaDIAReader
from benchmark.tools.diabert import DIABertReader
from benchmark.tools.delpi import DelPiReader

tool_to_reader_class = {
    "msgf": MSGFReader,
    "sage": SageReader,
    "diann-2.6.0": DIANNReader,
    "alphadia": AlphaDIAReader,
    "delpi": DelPiReader,
    "diabert": DIABertReader,
}
