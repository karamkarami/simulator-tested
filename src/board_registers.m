function regs = board_registers(~, sys)
%BOARD_REGISTERS  Initial TVR control registers, indexed by address + 1.
v = sys.vbdr;
regs = zeros(256, 1);
regs(0+1) = v.mode;
regs(1+1) = v.codeIndex;
regs(2+1) = v.rfIndex;
regs(5+1) = v.prtIndex;
regs(40+1) = v.operationMode;
end
