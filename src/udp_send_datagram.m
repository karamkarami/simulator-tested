function udp_send_datagram(u, packet)
%UDP_SEND_DATAGRAM  Send one datagram (uint8 row vector) with the sender u (udp_sender_open.m).
if strcmp(u.kind, 'udpport')
    write(u.obj, packet, 'uint8', u.host, u.port);
else
    u.datagram.setData(typecast(packet, 'int8'));
    u.obj.send(u.datagram);
end
end
